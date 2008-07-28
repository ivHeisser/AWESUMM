function showvel(file,iter,xpts,ypts,yoffset,mytitle,fignum)
%
%--------------- Solution---------------------------------------------------
%
% required variables:
%  u,x,y,z,nx,ny,nz,dim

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

%file='test.';
eps=0.0;
plot_type = 'surf';
j_range=[0 20]; 
bounds=[0];
az=0;
el=90;
slev=0.9;
station_num=iter;
%fignum=1;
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

 
     [u,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num);  
     [u2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num);  
     u=u2./u;
 
     [v,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num);  
     [v2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num);  
     v=v2./v;  
cd('mfiles')    

KE=u.^2+v.^2;
params=['k'; 'b'; 'r'; 'g'; 'm']
szs=[4,3,2,2,2]
figure(fignum)
for j=0:4
    yind=min(max(round((length(y)-1)/4*j)+1,1),length(y));
    centerline=y(yind)
    plot(x,KE(yind,:),params(j+1,:),'LineWidth',szs(j+1))
    tempstr=strcat('y=',num2str(centerline))
    forleg(1:length(tempstr),j+1)=tempstr;
    title(strcat('KE',' profile'),'FontSize',18)
    hold on
end
legend(forleg')
set(gca,'FontSize',16)
hold off

figure(fignum+1)
for j=0:4
    xind=min(max(round((length(x)-1)/4*j)+1,1),length(x));
    centerline=x(xind)
    plot(y,KE(:,xind),params(j+1,:),'LineWidth',szs(j+1))
    tempstr=strcat('x=',num2str(centerline))
    forleg2(1:length(tempstr),j+1)=tempstr;
    title(strcat('KE',' profile'),'FontSize',18)
    hold on
end
legend(forleg2')
set(gca,'FontSize',16)
hold off


figure(fignum+2)
    
xstp=floor(length(x)/xpts);
ystp=floor(length(y)/ypts);

 
  fprintf('time = %12.8f\n', time);     % 6/7/07 addition
  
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
    xmin=min(x);
    xmax=max(x);
    ymin=min(y)+yoffset;
    ymax=max(y)-yoffset;
    ybeg=fix(yoffset/(max(y)-min(y))*length(y));
    yend=length(y)-fix(yoffset/(max(y)-min(y))*length(y));
    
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
    zmin=min(min(min(KE(ybeg:yend,:,:))));
    zmax=max(max(max(KE(ybeg:yend,:,:))));
   
    for zslice = 1:nz
      set(cla,'nextplot','replace')
      clf;
      l1=0.1;b1=0.1;w1=0.75;h1=0.75;
      ax1 = axes('position',[l1,b1,w1,h1]);
      surface(x,y,KE(:,:,zslice))
      shading interp
      view(az,el);
      % for vorticity to look nice use :    vor_pal;
      %  wmax = max(max(abs(u(:,:,zslice))))
      caxis([zmin zmax]);
      %ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
      %set(ax2,'fontsize',16);
      set(gcf,'renderer','zbuffer');
      set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
      set(gca,'PlotBoxAspectRatio',[1 3 1])
      set(gca,'FontSize',16)
      %set(gca,'View',[40 30])
      %colorbar(ax2,'peer',ax1);
      %mycolorbar('vert');
      colorbar('vert','FontSize',16)
      zlabel('solution')
      if( nz ~= 1 )
	title(['Solution, zSlice =' , num2str(zslice) ])
	fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
      else
	title('KE','FontSize',18)
      end
      %xlabel('x')
      %ylabel('y')
      set(gca,'clim',[zmin,zmax])
      if( nz ~= 1 ) 
	pause;
      end
    end

figure(fignum+3)
    
xstp=floor(length(x)/xpts);
ystp=floor(length(y)/ypts);

 
  fprintf('time = %12.8f\n', time);     % 6/7/07 addition
  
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
    xmin=min(x);
    xmax=max(x);
    ymin=min(y)+yoffset;
    ymax=max(y)-yoffset;
    ybeg=fix(yoffset/(max(y)-min(y))*length(y));
    yend=length(y)-fix(yoffset/(max(y)-min(y))*length(y));
    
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
    zmin=min(min(min(u(ybeg:yend,:,:))));
    zmax=max(max(max(u(ybeg:yend,:,:))));
   
    for zslice = 1:nz
      set(cla,'nextplot','replace')
      clf;
      l1=0.1;b1=0.1;w1=0.75;h1=0.75;
      ax1 = axes('position',[l1,b1,w1,h1]);
      quiver(x(1:xstp:end),y(1:ystp:end),u(1:ystp:end,1:xstp:end,zslice),v(1:ystp:end,1:xstp:end,zslice))
      view(az,el);
      % for vorticity to look nice use :    vor_pal;
      %  wmax = max(max(abs(u(:,:,zslice))))
      %caxis([zmin zmax]);
      %ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
      %set(ax2,'fontsize',16);
      set(gcf,'renderer','zbuffer');
      set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
      set(gca,'PlotBoxAspectRatio',[1 3 1])
      set(gca,'FontSize',16)
      %set(gca,'View',[40 30])
      %colorbar(ax2,'peer',ax1);
      %mycolorbar('vert');
      zlabel('solution')
      if( nz ~= 1 )
	title(['Solution, zSlice =' , num2str(zslice) ])
	fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
      else
	title(mytitle,'FontSize',18)
      end
      %xlabel('x')
      %ylabel('y')
      set(gca,'clim',[zmin,zmax])
      if( nz ~= 1 ) 
	pause;
      end
    end
    
  
  hold off
  
minsol=min(min(u))
maxsol=max(max(u))

