function showsol(myplot_comp,filebase,iter,xoffset,myAt,mydelp,numlines,fignum)
%
%--------------- Solution---------------------------------------------------
%
% required variables:
%  u,x,y,z,nx,ny,nz,dim

close all
myAt=myAt/(1.0-2.0*mydelp);
file=strcat(filebase,'.')

spm='s'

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

%numlines=0 %4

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

if ( strcmp(myplot_comp , 'rho') )
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
min(u_var(:))
max(u_var(:))
size(u_var)
elseif (strcmp(myplot_comp , 'rhou'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'rhov'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'rhow'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'rhoe'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'E_Total',[j_min,j_max],station_num,spm);  
elseif (strcmp(myplot_comp , 'rhoY'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);  
elseif (strcmp(myplot_comp , 'P'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);  
elseif (strcmp(myplot_comp , 'T'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
      [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
      [u_var3,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
      u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0/(1.0-myAt^2)));
elseif (strcmp(myplot_comp , 'u'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);  
     u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'v'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);  
     u_var=u_var2./u_var;  
elseif (strcmp(myplot_comp , 'w'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);  
     u_var=u_var2./u_var;       
elseif (strcmp(myplot_comp , 'e'))    
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'E_Total',[j_min,j_max],station_num,spm);  
     u_var=u_var2./u_var;      
elseif (strcmp(myplot_comp , 'Y'))   
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);  
     u_var=u_var2./u_var;  
 elseif (strcmp(myplot_comp , 'X'))   
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);  
     u_var=u_var2./u_var;      
     u_var=1.0./(1.0-(1.0+myAt)./(1.0-myAt)*(1.0-1.0./u_var));
 elseif (strcmp(myplot_comp , 'KE'))   
     [u_var,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);  
     [u_var2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);  
     [v2,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);  
     u_var=(u_var2./u_var).^2+(v2./u_var).^2;      
else
    cd('mfiles')    
    stop
end
cd('mfiles')   

params=['k'; 'b'; 'r'; 'g'; 'm']
szs=[4,3,2,2,2]
figure(fignum)
for j=0:numlines-1
    yind=min(max(round((length(y)-1)/4*j)+1,1),length(y));
    centerline=y(yind)
    plot(x,u_var(yind,:),params(j+1,:),'LineWidth',szs(j+1))
    tempstr=strcat('y=',num2str(centerline))
    forleg(1:length(tempstr),j+1)=tempstr;
    title(strcat(myplot_comp,' profile'),'FontSize',18)
    hold on
end
legend(forleg')
set(gca,'FontSize',16)
hold off
%orient landscape
curstr=strcat('plots/',filebase,'_ylines_',myplot_comp,'.fig');
saveas(gcf,curstr)
%curstr=strcat('plots/',filebase,'_ylines_',myplot_comp,'.eps');
%print('-depsc2',curstr)
%curstr=strcat('plots/',filebase,'_ylines_',myplot_comp,'.jpg');
%print('-djpeg',curstr)

figure(fignum+1)
for j=0:numlines-1
    xind=min(max(round((length(x)-1)/4*j)+1,1),length(x));
    centerline=x(xind)
    plot(y,u_var(:,xind),params(j+1,:),'LineWidth',szs(j+1))
    tempstr=strcat('x=',num2str(centerline))
    forleg2(1:length(tempstr),j+1)=tempstr;
    title(strcat(myplot_comp,' profile'),'FontSize',18)
    hold on
end
legend(forleg2')
set(gca,'FontSize',16)
hold off
%orient landscape
curstr=strcat('plots/',filebase,'_xlines_',myplot_comp,'.fig');
saveas(gcf,curstr)
%curstr=strcat('plots/',filebase,'_xlines_',myplot_comp,'.eps');
%print('-depsc2',curstr)
%curstr=strcat('plots/',filebase,'_xlines_',myplot_comp,'.jpg');
%print('-djpeg',curstr)

figure(fignum+2)
    
  
  fprintf('time = %12.8f\n', time);     % 6/7/07 addition
  
  if ( dim == 2 )&((strcmp(plot_type,'isosurface'))|(strcmp(plot_type,'slice')))
    plot_type = 'surf';
  end
  
  fprintf(1,'size(u_var) =');
  disp(size(u_var));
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
  
    xmin=min(x)+xoffset;
    xmax=max(x)-xoffset;
    ymin=min(y);
    ymax=max(y);
    xbeg=max(fix(xoffset/(max(x)-min(x))*length(x)),1);
    xend=length(x)-fix(xoffset/(max(x)-min(x))*length(x));
    
  if( strcmp(plot_type  , 'surf'))
    if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
      zmin=min(min(min(u_var)));
      zmax=max(max(max(u_var)));
    else
      zmin=min(min(u_var));
      zmax=max(max(u_var));
    end
    if( zmin == zmax ) 
      zmin = zmin -1;
      zmax= zmax +1;
    end
    zmin=min(min(min(u_var(:,xbeg:xend,:))));
    zmax=max(max(max(u_var(:,xbeg:xend,:))));
 
    for zslice = 1:nz
      set(cla,'nextplot','replace')
      clf;
      l1=0.1;b1=0.1;w1=0.75;h1=0.75;
      ax1 = axes('position',[l1,b1,w1,h1]);
      surface(y,x,u_var(:,:,zslice)');
%      surface(x,y,u_var(:,:,zslice));
      shading interp;
      view(az,el);
      % for vorticity to look nice use :    vor_pal;
      %  wmax = max(max(abs(u_var(:,:,zslice))))
      if zmin==zmax
        zmin=zmax-1
      end
      caxis([zmin zmax]);
      %ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
      %set(ax2,'fontsize',16);
      set(gcf,'renderer','zbuffer');
      set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
      set(gca,'PlotBoxAspectRatio',[1 3 1])
      set(gca,'FontSize',16)
      %set(gca,'View',[40 30])
      %colorbar(ax2,'peer',ax1);
      colorbar('vert','FontSize',16);
      zlabel('solution')
      if( nz ~= 1 )
	title(['Solution, zSlice =' , num2str(zslice) ])
	fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
      else
	title('','FontSize',18)
      end
      %xlabel('x')
      %ylabel('y')
      set(gca,'clim',[zmin,zmax])
      if( nz ~= 1 ) 
	pause;
      end
    end
    
  elseif( strcmp(plot_type , 'contour'))
    for zslice = 1:nz
      set(cla,'nextplot','replace')
      clf;
      l1=0.1;b1=0.1;w1=0.75;h1=0.75;
      ax1 = axes('position',[l1,b1,w1,h1]);
      set(ax1,'fontsize',16); 
      mycontourf(x,y,u_var(:,:,zslice),100); %was 32 contour levels
      if color_scheme == 1 
	vor_pal;
	wmax = max(max(abs(u_var(:,:,zslice))))
	wmin = -wmax;
      else
	wmin = min(min(u_var(:,:,zslice)))
	wmax = max(max(u_var(:,:,zslice)))
      end
      axis([xmin xmax ymin ymax]);
      caxis([wmin wmax]);
      view(0,90);
      ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
      set(ax2,'fontsize',16);
      colorbar(ax2,'peer',ax1);
      set(gcf,'renderer','zbuffer');
      if( nz ~= 1 )
	title(['Solution, zSlice =' , num2str(zslice) ])
	fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
      else
	title(['Solution' ])
      end
      %xlabel('x')
      %ylabel('y')
      set(gca,'clim',[wmin,wmax])
      if( nz ~= 1 ) 
	pause;
      end
    end
    
  elseif(  strcmp(plot_type , 'isosurface'))
    clf;
    % Smooth data
    ws(:,:,:) = smooth3(u_var(:,:,:));
    clear w;
    
    % Set up coordinate grid
    wmin = min(min(min(ws(:,:,:))));
    wmax = max(max(max(ws(:,:,:))));
    wmin=0;
    wmax=1;
    s = [0 0 0];
    s(1) = size(ws,1);
    s(2) = size(ws,2);
    s(3) = size(ws,3);
    x=linspace(xmin,xmax,s(1));
    y=linspace(ymin,ymax,s(2));
    z=linspace(zmin,zmax,s(3));
    [x,y,z]=meshgrid(x,y,z);
    slev = wmin+slev./100.*(wmax-wmin)
    %slev = [0.15 0.75]
    
    
    % Plot the obstacle
    % -----------------
    
    if( strcmp(obstacle  , 'sphere'))
      [x1,y1,z1] = sphere(20);
      x1=0.5.*x1; y1=0.5.*y1; z1=0.5.*z1;
      surf(x1,y1,z1,'FaceColor',[0.8 0.8 0.8], 'EdgeColor', 'none')
    elseif( strcmp(obstacle  , 'cylinder'))
      [x1,y1,z1] = cylinder;
      x1=0.5.*x1; y1=0.5.*y1; z1=(xmax-xmin)*(z1-0.5);
      surf(x1,y1,z1,'FaceColor',[0.8 0.8 0.8], 'EdgeColor', 'none')
    elseif( strcmp(obstacle  , 'none'))
      fprintf(1,'None obstacle plot \n');
    else
      fprintf(1,'Unknown obstacle: %s \n',plot_type);  
      return
    end
    
    
    % Plot isosurfaces
    opengl autoselect
    %hold on
    for i=1:length(slev)
      slev
      hold on
      hiso1 = patch(isosurface(x,y,z,ws(:,:,:), slev(i),ws(:,:,:)),'FaceColor', 'interp','FaceAlpha', 0.5, 'EdgeColor', 'none');
      %hiso2 = patch(isosurface(x,y,z,ws(:,:,:),-slev(i),ws(:,:,:)),'FaceColor', 'interp','FaceAlpha', 0.5, 'EdgeColor', 'none');
      set(hiso1,'SpecularExponent',15);
      %set(hiso2,'SpecularExponent',15);
      isonormals(x,y,z,ws(:,:,:),hiso1);
      %isonormals(x,y,z,ws(:,:,:),hiso2);
    end
    hold off
    view(az,el);
    
    if( dim == 2 )
      vor_pal;
      caxis([-wmax,wmax]);
    else
      colormap jet
      caxis([0 , wmax]);
    end
    colormap jet
    caxis([wmin , wmax]);
    
    colorbar('vert');
    daspect([1,1,1]);
    lighting phong;
    [ylight,xlight,zlight] = sph2cart(az,el,1);
    light('Position',[xlight+1  -ylight+1  zlight+1],'Style','infinite');
    light('Position',[xlight-1  -ylight-1  zlight+1],'Style','infinite');
    alpha(0.5) 
    alphamap('increase',.3) 
    axis([xmin xmax ymin ymax zmin zmax]);
    %xlabel('X');ylabel('Y');zlabel('Z');
    set(gcf,'Renderer','OpenGL');
    %title('Solution')   
    %xlabel('x')
    %ylabel('y')
    grid on;
    set(gca,'clim',[wmin,wmax])
  elseif(  strcmp(plot_type , 'slice'))
    figure(fignum)
    clf;
    sliceomatic(u_var)
  else 
    fprintf(1,'Unknown plot_type: %s \n',plot_type);  
    return
  end
  title(myplot_comp,'FontSize',18)
  
  hold off
  
%myplot_comp
%axis([0 2*pi ybd ybu])
%xlabel('x','FontSize',18)
%ylabel('y','FontSize',18)
%title(myplot_comp,'FontSize',18)
%colorbar
%shading interp
%orient landscape
curstr=strcat('plots/',filebase,'_',myplot_comp,'.fig');
saveas(gcf,curstr)
%curstr=strcat('plots/',filebase,'_',myplot_comp,'.eps');
%print('-depsc2',curstr)
%curstr=strcat('plots/',filebase,'_',myplot_comp,'.jpg');
%print('-djpeg',curstr)
close all

disp('minval=')
disp(min(u_var(:)))
disp('maxval=')
disp(max(u_var(:)))
