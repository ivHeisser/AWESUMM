function showsol(filebase,iter,xoffset)

close all
file=strcat(filebase,'.')

spm='s'

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl '..' pl 'post_process']

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)
cd('..')

eps=0.0;
plot_type = 'surf';
j_range=[0 20]; 
bounds=[0];
az=0;
el=90;
slev=0.9;
station_num=iter;
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];

mrkcl = 'k'
mrksz = 1.0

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
 
plot_component='Density_rho';
maxrat=3;
 
  [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
      = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0,spm);
  
cd('mfiles')   

  fprintf('time = %12.8f\n', time);     % 6/7/07 addition
  
    xbeg=max(fix(xoffset/(xmax-xmin)*length(xstm)),1);
    xend=length(xstm)-fix(xoffset/(xmax-xmin)*length(xstm));
    xmin=xmin+xoffset;
    xmax=xmax-xoffset;
    if zmax == zmin
       zmin=zmax-1;
    end   
 
    plotdim = 3;
    if( dim == 3 )
      plot3(xstm,ystm,zstm,'o','Markersize',mrksz,'MarkerEdgeColor',mrkcl,'MarkerEdgeColor',mrkcl)
      set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
      minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
      yasp=min((ymax-ymin)/minlen,maxrat);
      xasp=min((xmax-xmin)/minlen,maxrat);
      zasp=min((zmax-zmin)/minlen,maxrat);
      set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
      set(gca,'FontSize',16)
      grid on
    else
      plot(ystm,xstm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
      minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
      yasp=min((ymax-ymin)/minlen,maxrat);
      xasp=min((xmax-xmin)/minlen,maxrat);
      zasp=min((zmax-zmin)/minlen,maxrat);
      set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
      set(gca,'FontSize',16)
      set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax]);
    end
    view(az,el);

  title('Grid','FontSize',18)

curstr=strcat('plots/',filebase,'_grid_',num2str(iter),'.fig');
saveas(gcf,curstr)
close all

