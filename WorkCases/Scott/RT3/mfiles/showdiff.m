function [minval,maxval] = showdiff(xoffset,yshift1,yshift2,maxrat,myAt,mydelp,Fr,T0,numlines,clo,chi,opfigs,saveit,spm,myplot_comp,filebase1,filebase2,iter,iter2)

close all
close all hidden

myAt=myAt/(1.0-2.0*mydelp);
file=strcat(filebase1,'.')

%spm='s'
justsave=0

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

if iter<10
    checkfilename=['results/c', file,'000',int2str(iter),'.res'];
elseif iter<100
    checkfilename=['results/c', file,'00',int2str(iter),'.res'];
elseif iter<1000
     checkfilename=['results/c', file,'0',int2str(iter),'.res'];
else
    checkfilename=['results/c', file,int2str(iter),'.res'];
end
if exist(checkfilename)==0 && spm=='s'
    display(['FILE DOES NOT EXIST... yet? :: ', checkfilename])
    cd('mfiles')
    stop
end

if iter2<10
    checkfilename=['results/c', file,'000',int2str(iter2),'.res'];
elseif iter2<100
    checkfilename=['results/c', file,'00',int2str(iter2),'.res'];
elseif iter2<1000
     checkfilename=['results/c', file,'0',int2str(iter2),'.res'];
else
    checkfilename=['results/c', file,int2str(iter2),'.res'];
end
if exist(checkfilename)==0 && spm=='s'
    display(['FILE DOES NOT EXIST... yet? :: ', checkfilename])
    cd('mfiles')
    stop
end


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
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)));
elseif (strcmp(myplot_comp , 'dP'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
     u_var=u_var-T0;
elseif (strcmp(myplot_comp , 'delrho'))
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density',[j_min,j_max],station_num,spm);
    len1=size(x1);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density',[j_min,j_max],0,spm);
    len2=size(x);
    stp1=1;
    stp2=1;
    if len1>len2
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'delP'))
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    len1=size(x1);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],0,spm);
    len2=size(x);
    stp1=1;
    stp2=1;
    if len1>len2
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'dT'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)))-T0;
elseif (strcmp(myplot_comp , 'buoy'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    du_var=u_var;
    if dim==2
        du_var(:,2:end)  =(u_var(:,2:end)  -u_var(:,1:end-1)  )/(x(2)-x(1));
    else
        du_var(:,2:end,:)=(u_var(:,2:end,:)-u_var(:,1:end-1,:))/(x(2)-x(1));        
    end
    du_var(1,:,:)=du_var(2,:,:);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density',[j_min,j_max],station_num,spm);
    u_var=-(du_var+u_var/Fr^2);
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
  elseif (strcmp(myplot_comp , 'cT'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    u_var=sqrt(u_var2./u_var);  
else
    cd('mfiles')
    stop
end
cd('mfiles')

u_tmp=u_var;
Ly=max(y)-min(y);
yfrac=1.0-yshift1/Ly;
yind=min(   max(   round((length(y))*yfrac)     ,1)    ,length(y));
u_var(1:length(y)-yind,:)=u_tmp(yind:end-1,:);
u_var(length(y)-yind+1:end,:)=u_tmp(1:yind,:);

    len_1=size(x);
       x_1=x;
       y_1=y;
       z_1=z;

u_var_1=u_var;
file=strcat(filebase2,'.')
cd(local_dir)
cd('..')
station_num=iter2;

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
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)));
elseif (strcmp(myplot_comp , 'dP'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
     u_var=u_var-T0;
elseif (strcmp(myplot_comp , 'delrho'))
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density',[j_min,j_max],station_num,spm);
    len1=size(x1);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density',[j_min,j_max],0,spm);
    len2=size(x);
    stp1=1;
    stp2=1;
    if len1>len2
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'delP'))
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    len1=size(x1);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],0,spm);
    len2=size(x);
    stp1=1;
    stp2=1;
    if len1>len2
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'dT'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)))-T0;
elseif (strcmp(myplot_comp , 'buoy'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    du_var=u_var;
    if dim==2
        du_var(:,2:end)  =(u_var(:,2:end)  -u_var(:,1:end-1)  )/(x(2)-x(1));
    else
        du_var(:,2:end,:)=(u_var(:,2:end,:)-u_var(:,1:end-1,:))/(x(2)-x(1));        
    end
    du_var(1,:,:)=du_var(2,:,:);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density',[j_min,j_max],station_num,spm);
    u_var=-(du_var+u_var/Fr^2);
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
elseif (strcmp(myplot_comp , 'cT'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    u_var=sqrt(u_var2./u_var);
else
    cd('mfiles')
    stop
end
cd('mfiles')

u_tmp=u_var;
Ly=max(y)-min(y);
yfrac=1.0-yshift2/Ly;
yind=min(   max(   round((length(y))*yfrac)     ,1)    ,length(y));
u_var(1:length(y)-yind,:)=u_tmp(yind:end-1,:);
u_var(length(y)-yind+1:end,:)=u_tmp(1:yind,:);


    len_2=size(x);
    stp1=1;
    stp2=1;
    if len_1>len_2
       stp1=round(len_1(1)/len_2(1));
    else
       stp2=round(len_2(1)/len_1(1));
       x=x_1;
       y=y_1;
       z=z_1;
    end

u_var=u_var_1(1:stp1:end,1:stp1:end)-u_var(1:stp2:end,1:stp2:end);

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
if numlines>1
    if (opfigs==1)
        figure
    end
    for j=1:numlines
        yind=min(max(round((length(y)-1)/(numlines-1)*(j-1))+1,1),length(y));
        centerline=y(yind)
        plot(x,u_var(yind,:,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('y=',num2str(centerline))
        forleg(1:length(tempstr),j)=tempstr;
        hold on
    end
    set(gca,'xlim',[min(x(:))+xoffset max(x(:))-xoffset])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    title(strcat(myplot_comp,' profile'),'FontSize',18)
    legend(forleg','Location','BestOutside')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase1,'_df_ylines_',myplot_comp,'_',num2str(iter),'.fig');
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
        plot(y,u_var(:,xind,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('x=',num2str(centerline))
        forleg2(1:length(tempstr),j)=tempstr;
        hold on
    end
    set(gca,'xlim',[min(y(:)) max(y(:))])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    title(strcat(myplot_comp,' profile'),'FontSize',18)
    legend(forleg2','Location','BestOutside')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase1,'_df_xlines_',myplot_comp,'_',num2str(iter),'.fig');
    if saveit==1
        saveas(gcf,curstr)
    end
end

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
ymax=2*ymax-ymin
xbeg=max(fix(xoffset/(max(x)-min(x))*length(x)),1);
xend=length(x)-fix(xoffset/(max(x)-min(x))*length(x));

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
if clo<chi
    zmin=clo;
    zmax=chi;
end

if (opfigs==1)
    figure
end
for zslice = 1:nz
    set(cla,'nextplot','replace')
    clf;
    l1=0.1;b1=0.1;w1=0.75;h1=0.75;
    ax1 = axes('position',[l1,b1,w1,h1]);
    surface(y,x,u_var(:,:,zslice)');
hold on
    surface(y+max(y(:)),x,u_var(:,:,zslice)');
hold off
    shading interp;
    view(az,el);
    if zmin==zmax
        zmin=zmax-1
    end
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
    colorbar('vert','FontSize',16);
    zlabel('solution')
    if( nz ~= 1 )
        title(['Solution, zSlice =' , num2str(zslice) ])
        fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
    else
        title(myplot_comp,'FontSize',18)
    end
    set(gca,'clim',[zmin,zmax])
    if( nz ~= 1 )
        pause;
    end
end
title(myplot_comp,'FontSize',18)

hold off

if clo<chi
    caxis([clo chi])
end
curstr=strcat('plots/',filebase1,'_df_',myplot_comp,'_',num2str(iter),'.fig');
if saveit==1
    saveas(gcf,curstr)
end
if justsave == 1
    close all
    close all hidden
end

minval=min(u_var(:));
maxval=max(u_var(:));

disp('minval=')
disp(min(u_var(:)))
disp('maxval=')
disp(max(u_var(:)))
