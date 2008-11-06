function showme3D_Shanon(file,ivar1, var1, ivar2, var2, ivar3, var3, ivar4, var4, ivar5, var5, ivar6, var6, igrid, iter)
close all

%Info on types of plots, 
  cntnum=100;   %sets number of contours

typeall=[2, 1, 1, 1, 1, 1];     %type:  1-contourf, 2-surf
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
j_range= [0 20];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum='s';

%Plot variable(s)
set(0, 'Units', 'inches')
%scrsz = get(0,'ScreenSize')
figure('Position',[0, 0, 5, 5])

if itotal==1
    subplot(1, 1+igrid, 1)
    plotvar(indices(1), typeall(indices(1)))
    if igrid==1
      subplot(1, 1+igrid, 2)
      plotgrid
    end
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)), '.jpg']
    saveas(gcf, name)
elseif itotal==2
    subplot(1, 2+igrid, 1)
    plotvar(indices(1), typeall(indices(1)))
    subplot(1, 2+igrid, 2)
    plotvar(indices(2), typeall(indices(2)))
    if igrid==1
      subplot(1, 2+igrid, 3)
      plotgrid
    end
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)), '.jpg']
    saveas(gcf, name)
elseif itotal==3
    subplot(2, 2, 1)
    plotvar(indices(1), typeall(indices(1)))
    subplot(2, 2, 2)
    plotvar(indices(2), typeall(indices(2)))
    subplot(2, 2, 3)
    plotvar(indices(3), typeall(indices(3)))
    if igrid==1
      subplot(2, 2, 4)
      plotgrid
    end
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)),num2str(indices(3)), '.jpg']
    saveas(gcf, name)
elseif itotal==4
    subplot(2, 2, 1)
    plotvar(indices(1), typeall(indices(1)))
    subplot(2, 2, 2)
    plotvar(indices(2), typeall(indices(2)))
    subplot(2, 2, 3)
    plotvar(indices(3), typeall(indices(3)))
    subplot(2, 2, 4)
    plotvar(indices(4), typeall(indices(4)))
    name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)),num2str(indices(3)),num2str(indices(4)), '.jpg']
    saveas(gcf, name)
    close all
    if igrid==1
      figure
      plotgrid
      name=['ImageFiles/', file, num2str(iter),'_', num2str(indices(1)),num2str(indices(2)),num2str(indices(3)),num2str(indices(4)),'_grid', '.jpg']
      saveas(gcf, name)  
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

  [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,var,j_range,station_num, procnum);

if type==1
mycontourf(x, y, u_var, cntnum)
title(var, 'fontsize', 16, 'fontweight', 'b')
xlabel('x', 'fontsize', 14, 'fontweight', 'b')
ylabel('y', 'fontsize', 14, 'fontweight', 'b')
colorbar
elseif type==2
surf(x, y, u_var)
shading interp
title(var, 'fontsize', 16, 'fontweight', 'b')
xlabel('x', 'fontsize', 14, 'fontweight', 'b')
ylabel('y', 'fontsize', 14, 'fontweight', 'b')
colorbar
end
end

function plotgrid

[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
     = res2matlab(file,eps,bounds,var1,j_range(1),j_range(2),station_num,1,x0,n0);
 
plot(xstm,ystm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
 
title('Adaptive Grid', 'fontsize', 16, 'fontweight', 'b')
xlabel('x', 'fontsize', 14, 'fontweight', 'b')
ylabel('y', 'fontsize', 14, 'fontweight', 'b')


end

end
