function showsol_gen(saveit,spm,myplot_comp,filebase,station_num)
%plot solution in variable colors
%written by Scot Reckinger
%___________________________________________________________________________________________
%INPUTS
% saveit      - set 1 to save .fig... set 0 to not save figure
% spm         - 's' for serial... 'p' for parallel
% myplot_comp - variable name of component to be plotted
% filebase    - file_gen from .inp file... without the '.' at the end... I add it automatically
% station_num - station number (# of the .res file)
%___________________________________________________________________________________________
% PARAMETERS

casefoldersup = 1; %number of folders to climb up to get to the root of the case
ppfoldersup = 4;   %number of folder to climb up to get to the trunk of the code

slicenum = 1;  %for 3d cases, slice number to plot... set 0 to sweep through all planes with pauses in between
dimtoslice = 1; %dimension to be sliced in for 3d cases with slicenum not equal to 0

docont=2; %set 1 to use mycontourf, set 0 to use surf
%___________________________________________________________________________________________




function showvel_gen(xoffset,yshift,maxrat,numlines,xpts,ypts,usej,jtouse,saveit,spm,filebase,iter)
close all
file=strcat(filebase,'.')
%spm='s'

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

%maxrat=10;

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

if usej==1
    j_max=jtouse
end

station_num=iter;

cd('..')

[u,x,y,z,nx,ny,nz,dim,time] ...
    =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
[u2,x,y,z,nx,ny,nz,dim,time] ...
    =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
u=u2./u;

[v,x,y,z,nx,ny,nz,dim,time] ...
    =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
[v2,x,y,z,nx,ny,nz,dim,time] ...
    =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
v=v2./v;

if dim == 3
    [w,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [w2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
    w=w2./w;
end

u_tmp=u;
v_tmp=v;
if dim==3
    w_tmp=w;
end
Ly=max(y)-min(y);
yfrac=1.0-yshift/Ly;
yind=min(   max(   round((length(y))*yfrac)     ,1)    ,length(y));

u(1:length(y)-yind,:)=u_tmp(yind:end-1,:);
u(length(y)-yind+1:end,:)=u_tmp(1:yind,:);
v(1:length(y)-yind,:)=v_tmp(yind:end-1,:);
v(length(y)-yind+1:end,:)=v_tmp(1:yind,:);
if dim==3
    w(1:length(y)-yind,:)=w_tmp(yind:end-1,:);
    w(length(y)-yind+1:end,:)=w_tmp(1:yind,:);
end


cd('mfiles')

KE=u.^2+v.^2;
if dim == 3
    KE=KE+w.^2;
end

maxcol=0.8
numcolorints=ceil((numlines-1)/6)
rgbarray=zeros(numcolorints*6+1,3)
rgbarray(1,:)=[0 0 0]
for i=1:numcolorints
    curval=(numcolorints-i+1)/numcolorints*maxcol
    rgbarray((i-1)*6+2,:)=[0 0 curval]
    rgbarray((i-1)*6+3,:)=[0 curval 0]
    rgbarray((i-1)*6+4,:)=[curval 0 0]
    rgbarray((i-1)*6+5,:)=[0 curval curval]
    rgbarray((i-1)*6+6,:)=[curval 0 curval]
    rgbarray((i-1)*6+7,:)=[curval curval 0]
end
szs=4:-2/numlines:2

if numlines > 1
    if (opfigs==1)
        figure
    end
    for j=1:numlines
        yind=min(max(round((length(y)-1)/(numlines-1)*(j-1))+1,1),length(y));
        centerline=y(yind)
        plot(x,KE(yind,:,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('y=',num2str(centerline))
        forleg(1:length(tempstr),j)=tempstr;
        title(['KE profile at time ', num2str(time,'%8.3f')],'FontSize',18)
        hold on
    end
    set(gca,'xlim',[min(x(:))+xoffset max(x(:))-xoffset])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    legend(forleg')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase,'_ylines_KE_',num2str(iter),'.fig')
    if saveit==1
        saveas(gcf,curstr)
    end
end

Lx=max(x)-min(x);
intfrac=1.0-2.0*xoffset/Lx;

if numlines > 1
    if (opfigs==1)
        figure
    end
    for j=1:numlines
        xind=min(max(round((length(x)-1)*intfrac/(numlines-1)*(j-1))+1+round(xoffset/Lx*(length(x)-1)),1),length(x));
        centerline=x(xind)
        plot(y,KE(:,xind,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('x=',num2str(centerline))
        forleg(1:length(tempstr),j)=tempstr;
        title(['KE profile at time ', num2str(time,'%8.3f')],'FontSize',18)
        hold on
    end
    set(gca,'xlim',[min(y(:)) max(y(:))])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    legend(forleg')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase,'_xlines_KE_',num2str(iter),'.fig')
    if saveit==1
        saveas(gcf,curstr)
    end
end

if usej==0
    xstp=max(floor((length(x)-1)/xpts),1);
    ystp=max(floor((length(y)-1)/ypts),1);
else
    xstp=1;
    ystp=1;
end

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
xmin=min(x)+xoffset;
xmax=max(x)-xoffset;
ymin=min(y);
ymax=max(y);
xbeg=max(fix(xoffset/(max(x)-min(x))*length(x)),1);
xend=length(x)-fix(xoffset/(max(x)-min(x))*length(x));

if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
    zmin=min(min(min(u)));
    zmax=max(max(max(u)));
else
    zmin=min(min(u));
    zmax=max(max(u));
end
if( zmin == zmax )
    zmin = zmax -1;
    zmax= zmax;
end
zmin=min(min(min(KE(:,xbeg:xend,:))))
zmax=max(max(max(KE(:,xbeg:xend,:))))
if( zmin == zmax )
    zmin = zmax -1;
    zmax= zmax;
end

if clo<chi
    zmin=clo;
    zmax=chi;
end

ymax=2*ymax-ymin;

    if (opfigs==1)
        figure
    end
for zslice = 1:nz
    set(cla,'nextplot','replace')
    clf;
    l1=0.1;b1=0.1;w1=0.75;h1=0.75;
    ax1 = axes('position',[l1,b1,w1,h1]);
    surface(y,x,KE(:,:,zslice)')
hold on
    surface(y+max(y(:)),x,KE(:,:,zslice)')
hold off
    shading interp
    view(az,el);
    caxis([zmin zmax]);
    set(gcf,'renderer','zbuffer');
    set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
    minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
    if dim==2
        minlen=min((xmax-xmin),(ymax-ymin));
    end
    yasp=min((ymax-ymin)/minlen,maxrat);
    xasp=min((xmax-xmin)/minlen,maxrat);
    zasp=min((zmax-zmin)/minlen,maxrat);
    set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
    set(gca,'FontSize',16)
    colorbar('vert','FontSize',16)
    zlabel('solution')
    if( nz ~= 1 )
        title(['Solution, zSlice =' , num2str(zslice),' at time ', num2str(time,'%8.3f')],'FontSize',18)
        fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
    else
        title(['KE at time ', num2str(time,'%8.3f')],'FontSize',18)
    end
    set(gca,'clim',[zmin,zmax])
    if( nz ~= 1 )
        pause;
    end
end

curstr=strcat('plots/',filebase,'_KE_',num2str(iter),'.fig')
if saveit==1
    saveas(gcf,curstr)
end
%close all
if usej==0
    xstp=max(floor((length(x)-1)/xpts),1);
    ystp=max(floor((length(y)-1)/ypts),1);
else
    xstp=1;
    ystp=1;
end


fprintf('time = %12.8f\n', time);     % 6/7/07 addition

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
xmin=min(x)+xoffset;
xmax=max(x)-xoffset;
ymin=min(y);
ymax=max(y);
xbeg=max(fix(xoffset/(max(x)-min(x))*length(x)),1);
xend=length(x)-fix(xoffset/(max(x)-min(x))*length(x));

if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
    zmin=min(min(min(u)));
    zmax=max(max(max(u)));
else
    zmin=min(min(u));
    zmax=max(max(u));
end
if( zmin == zmax )
    zmin = zmax -1;
    zmax= zmax;
end
zmin=min(min(min(u(:,xbeg:xend,:))));
zmax=max(max(max(u(:,xbeg:xend,:))));
if( zmin == zmax )
    zmin = zmax -1;
    zmax= zmax;
end
ymax=2*ymax-ymin;

    if (opfigs==1)
        figure
    end

for zslice = 1:nz
    set(cla,'nextplot','replace')
    clf;
    l1=0.1;b1=0.1;w1=0.75;h1=0.75;
    ax1 = axes('position',[l1,b1,w1,h1]);
    quiver(y(1:ystp:end),x(1:xstp:end),v(1:ystp:end,1:xstp:end,zslice)',u(1:ystp:end,1:xstp:end,zslice)')
hold on
    quiver(y(1:ystp:end)+max(y(:)),x(1:xstp:end),v(1:ystp:end,1:xstp:end,zslice)',u(1:ystp:end,1:xstp:end,zslice)')
hold off
    view(az,el);
    set(gcf,'renderer','zbuffer');
    set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
    minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
    if dim==2
        minlen=min((xmax-xmin),(ymax-ymin));
    end
    yasp=min((ymax-ymin)/minlen,maxrat);
    xasp=min((xmax-xmin)/minlen,maxrat);
    zasp=min((zmax-zmin)/minlen,maxrat);
    set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
    set(gca,'FontSize',16)
    zlabel('solution')
    if( nz ~= 1 )
        title(['Velocity, zSlice =' , num2str(zslice) ,' at time ', num2str(time,'%8.3f')],'FontSize',18)
        fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
    else
        title(['Velocity at time ', num2str(time,'%8.3f')],'FontSize',18)
    end
    set(gca,'clim',[zmin,zmax])
    if( nz ~= 1 )
        pause;
    end
end

curstr=strcat('plots/',filebase,'_vel_',num2str(iter),'.fig')
if saveit==1
    saveas(gcf,curstr)
end


minsol=min(min(u))
maxsol=max(max(u))

