function showsol(clo,chi,opfigs,saveit,intitle,usehighiter,dogrid,sidebyside,spm2,oth_comp,filebase2,iter2,spm1,myplot_comp,filebase,iter)
         %showsol(clo,chi,opfigs,saveit,intitle,spm,usehighiter,      sidebyside,oth_comp,filebase2,iter2,myplot_comp,filebase,iter)
if opfigs
close all
close all hidden
end
spm=spm1;

xoffset=6;
yshift=0;
maxrat=10;
myAt=0.1;
mydelp=0.01;
numlines=9;

Re=5000;
Fr=1;
Sc=1;
Pra=1;
gamma1=1.4;
gamma2=1.4;
Ma=1.2;
T0=1/Ma^2;

docont=0;

if filebase2==0
    filebase2=filebase;
end

myAt=myAt/(1.0-2.0*mydelp);
file=strcat(filebase,'.')
if intitle == 0
    intitle=myplot_comp;
end

R1=1/(1+myAt);
R2=1/(1-myAt);
cp1=gamma1*R1/(gamma1-1);
cp2=gamma2*R2/(gamma2-1);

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

%maxrat=10;
        
eps=0.0;
plot_type = 'surf';
j_range=[0 20];
bounds=[0];
az=0;
el=90;
slev=0.9;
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

%j_max=5;

if usehighiter==1
    foundit=0;
    iter=-1;
    while foundit==0
        iter=iter+1;
        if iter<10
            checkfilename=['../results/', file,'000',int2str(iter),'.res'];
        elseif iter<100
            checkfilename=['../results/', file,'00',int2str(iter),'.res'];
        elseif iter<1000
            checkfilename=['../results/', file,'0',int2str(iter),'.res'];
        else
            checkfilename=['../results/', file,int2str(iter),'.res'];
        end
        if exist(checkfilename)==0 && spm=='s'
            iter=iter-1;
            foundit=1;
        end       
    end
end

if iter==-1 && spm=='s'
    display(['THERE ARE NO FILES WITH THIS FORM... yet? :: ', checkfilename])
    stop
end

if iter<10
    checkfilename=['../results/', file,'000',int2str(iter),'.res'];
elseif iter<100
    checkfilename=['../results/', file,'00',int2str(iter),'.res'];
elseif iter<1000
     checkfilename=['../results/', file,'0',int2str(iter),'.res'];
else
    checkfilename=['../results/', file,int2str(iter),'.res'];
end
if exist(checkfilename)==0 && spm=='s'
    display(['FILE DOES NOT EXIST... yet? :: ', checkfilename])
    stop
end
station_num=iter;

numsits=1;
if iter2>-1
    numsits=2;
end
if iter2<0
    sidebyside=0;
end

for sit=1:numsits
    cd('..')
    spm=spm1;
    if sit==2
        spm=spm2;
    end
if ( strcmp(myplot_comp , 'rho') )
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    min(u_var(:))
    max(u_var(:))
    size(u_var)
    size(u_var(:,1))
    size(u_var(1,:))
    size(x)
    size(y)
elseif ( strcmp(myplot_comp , 'midrho') )
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    midind=(length(y)-1)/2
    for i=1:length(x)
       u_var(:,i) = u_var(:,i) - u_var(midind,i);
    end
elseif ( strcmp(myplot_comp , 'asymm') )
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    midind=(length(y)-1)/2
    size(u_var)
    for i=1:length(x)
       u_var(1:midind,i) = u_var(1:midind,i) - u_var(end:-1:midind+2,i);
       u_var(end:-1:midind+2,i)=-u_var(1:midind,i);
    end
    u_var(midind+1,:) = 0.0;
elseif (strcmp(myplot_comp , 'myvort'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var =u_var ./u_var3;
    u_var2=u_var2./u_var3;
    
    u_var3(:,3:end-2) = (u_var2(:,1:end-4)/6 - 4/3*u_var2(:,2:end-3) + 4/3*u_var2(:,4:end-1) - u_var2(:,5:end)/6)/2/(x(2)-x(1));
    u_var3(:,1) = (u_var2(:,2)-u_var2(:,1))/(x(2)-x(1));
    u_var3(:,2) = (u_var2(:,3)-u_var2(:,1))/(x(3)-x(1));
    u_var3(:,end-1) = (u_var2(:,end)-u_var2(:,end-2))/(x(3)-x(1));
    u_var3(:,end) = (u_var2(:,end)-u_var2(:,end-1))/(x(2)-x(1));
    u_var2=u_var3;

    u_var3(3:end-2,:) = (u_var(1:end-4,:)/6 - 4/3*u_var(2:end-3,:) + 4/3*u_var(4:end-1,:) - u_var(5:end,:)/6)/2/(y(2)-y(1));
    u_var3(1,:) = (u_var(end-2,:)/6 - 4/3*u_var(end-1,:) + 4/3*u_var(2,:) - u_var(3,:)/6)/2/(y(2)-y(1));
    u_var3(2,:) = (u_var(end-1,:)/6 - 4/3*u_var(1,:) + 4/3*u_var(3,:) - u_var(4,:)/6)/2/(y(2)-y(1));
    u_var3(end-1,:) = (u_var(end-3,:)/6 - 4/3*u_var(end-2,:) + 4/3*u_var(end,:) - u_var(2,:)/6)/2/(y(2)-y(1));
    u_var3(end,:) = (u_var(end-2,:)/6 - 4/3*u_var(end-1,:) + 4/3*u_var(2,:) - u_var(3,:)/6)/2/(y(2)-y(1));
    %u_var=u_var3;

    u_var = u_var2 - u_var3;
elseif (strcmp(myplot_comp , 'drhoudx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var;
elseif (strcmp(myplot_comp , 'rhodudx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var.*u_var3;
elseif (strcmp(myplot_comp , 'drhodx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    %u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    %u_var(:,1) = u_var(:,2); %u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);
    %u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    %u_var(:,end) = u_var(:,end-1); %u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
elseif (strcmp(myplot_comp , 'udrhodx'))
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var3=u_var3./u_var;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var.*u_var3;
elseif (strcmp(myplot_comp , 'drhodt'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var;    
elseif (strcmp(myplot_comp , 'ududx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var3=u_var./u_var3;
    u_var=u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var.*u_var3;
elseif (strcmp(myplot_comp , 'mydPdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);

    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end) = u_var(:,end-2);
    %u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    %u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    %u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    %u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
elseif (strcmp(myplot_comp , 'dpdx/rho'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var./u_var3;
elseif (strcmp(myplot_comp , 'dpdx/rho+g'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var./u_var3-1.0;
elseif (strcmp(myplot_comp , 'dpdx+rhog'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    %u_var(:,1) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    %u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    %u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    %u_var(:,end) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var=u_var+u_var3;
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end) = u_var(:,end-2);
    u_var(:,end-1) = u_var(:,end-2);
elseif (strcmp(myplot_comp , 'd2udx2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
elseif (strcmp(myplot_comp , 'd2udx2/rho'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_var./u_var3/Re;
elseif (strcmp(myplot_comp , 'dudt'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var3=u_var./u_var3;
    u_var=u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_vart=-u_var.*u_var3;
   
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_vart=u_vart-u_var./u_var3-1.0;
    
    
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_vart+u_var./u_var3*4/3/Re;
elseif (strcmp(myplot_comp , 'dYdx'))
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=-u_var;        
elseif (strcmp(myplot_comp , 'udYdx'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    u_var2=u_var2./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=-u_var.*u_var2;    
elseif (strcmp(myplot_comp , 'ddxrhodYdx/rho'))
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_var.*u_var3; 
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_var./u_var3/Re/Sc; 
elseif (strcmp(myplot_comp , 'dYdt'))
    
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    u_var2=u_var2./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_vart=-u_var.*u_var2;    

    
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_var.*u_var3; 
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_vart+u_var./u_var3/Re/Sc;  
elseif (strcmp(myplot_comp , 'udpdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_var=-u_var.*u_var2./u_var3;
elseif (strcmp(myplot_comp , 'gampdudx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var4,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var4=u_var4./u_var3;
    
    u_var4=((cp1-cp2)*u_var4+cp2)./((cp1-R1-cp2+R2)*u_var4+cp2-R2);
    
    u_var=-u_var4.*u_var2.*u_var;
elseif (strcmp(myplot_comp , 'gamdudx2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var4,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
 
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var4=((R1-R2)*u_var4+cp2)./((cp1-R1-cp2+R2)*u_var4+cp2-R2);
    
    u_var=u_var.^2.*u_var4/Re;
elseif (strcmp(myplot_comp , 'gamd2Tdx2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var3*(R1-R2)+R2*u_var2); 
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var3=((R1-R2)*u_var3./u_var2+cp2)./((cp1-R1-cp2+R2)*u_var3./u_var2+cp2-R2);
    
    u_var=u_var.*u_var3/Re/Pra;
elseif (strcmp(myplot_comp , 'gamrhodcpdxdTdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var3*(R1-R2)+R2*u_var2); 
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_vart=u_var;
    u_var=u_var3./u_var2;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
     
    u_var3=((R1-R2)*u_var3./u_var2+cp2)./((cp1-R1-cp2+R2)*u_var3./u_var2+cp2-R2);
    
    u_var=(cp1-cp2)*u_var.*u_var2.*u_vart.*u_var3/Re/Sc;
elseif (strcmp(myplot_comp , 'gamTddxrhocp/RdRdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_vart=u_var./(u_var3*(R1-R2)+R2*u_var2); 
    u_var=(R1-R2)*u_var3./u_var2+R2;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_var.*u_var2.*((cp1-cp2)*u_var3./u_var2+cp2)./((R1-R2)*u_var3./u_var2+R2);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
  
    u_var3=((R1-R2)*u_var3./u_var2+cp2)./((cp1-R1-cp2+R2)*u_var3./u_var2+cp2-R2);
    
    u_var=u_var.*u_vart.*u_var3/Re/Sc;
elseif (strcmp(myplot_comp , 'dpdt'))

    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    u_vartt=-u_var.*u_var2./u_var3;

    
    
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var4,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var4=u_var4./u_var3;
    
    u_var4=((cp1-cp2)*u_var4+cp2)./((cp1-R1-cp2+R2)*u_var4+cp2-R2);
    
    u_vartt=u_vartt-u_var4.*u_var2.*u_var;
    
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var4,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
 
    u_var=u_var./u_var3;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var4=((R1-R2)*u_var4+cp2)./((cp1-R1-cp2+R2)*u_var4+cp2-R2);
    
    u_vartt=u_vartt+u_var.^2.*u_var4/Re;

    
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var3*(R1-R2)+R2*u_var2); 
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var3=((R1-R2)*u_var3./u_var2+cp2)./((cp1-R1-cp2+R2)*u_var3./u_var2+cp2-R2);
    
    u_vartt=u_vartt+u_var.*u_var3/Re/Pra;

    
    
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var3*(R1-R2)+R2*u_var2); 
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_vart=u_var;
    u_var=u_var3./u_var2;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
     
    u_var3=((R1-R2)*u_var3./u_var2+cp2)./((cp1-R1-cp2+R2)*u_var3./u_var2+cp2-R2);
    
    u_vartt=u_vartt+(cp1-cp2)*u_var.*u_var2.*u_vart.*u_var3/Re/Sc;

    
    
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_vart=u_var./(u_var3*(R1-R2)+R2*u_var2); 
    u_var=(R1-R2)*u_var3./u_var2+R2;
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
    
    u_var=u_var.*u_var2.*((cp1-cp2)*u_var3./u_var2+cp2)./((R1-R2)*u_var3./u_var2+R2);
    
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = (u_var(:,2)-u_var(:,1))/(x(2)-x(1));
    u_var(:,2) = (u_var(:,3)-u_var(:,1))/(x(3)-x(1));
    u_var(:,end-1) = (u_var(:,end)-u_var(:,end-2))/(x(3)-x(1));
    u_var(:,end) = (u_var(:,end)-u_var(:,end-1))/(x(2)-x(1));
  
    u_var3=((R1-R2)*u_var3./u_var2+cp2)./((cp1-R1-cp2+R2)*u_var3./u_var2+cp2-R2);
    
    u_var=u_vartt+u_var.*u_vart.*u_var3/Re/Sc;
    
    
    
    
    
    
    
    
    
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
elseif (strcmp(myplot_comp , 'rhou2'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = u_var.*u_var2;
elseif (strcmp(myplot_comp , 'rhov2'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = u_var.*u_var2;
elseif (strcmp(myplot_comp , 'rhow2'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = u_var.*u_var2;
elseif (strcmp(myplot_comp , 'rhoY2'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = u_var.*u_var2;
elseif ( strcmp(myplot_comp , 'mrho') )
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Density',[j_min,j_max],station_num,spm);
    min(u_var(:))
    max(u_var(:))
    size(u_var)
elseif (strcmp(myplot_comp , 'mrhou'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_X-Mom',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'mrhov'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Y-Mom',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'mrhow'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Z-Mom',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'mrhoe'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_E',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'mrhoY'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Scalar_1',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'MagVort'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'MagVort',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'ComVort'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'ComVort',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'ComVort_1'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'ComVort_1',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'ComVort_2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'ComVort_2',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'ComVort_3'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'ComVort_3',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'MagVel'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'MagVel',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'NormS'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'NormS',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'P'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'mP'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Press',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'temp'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)));
elseif (strcmp(myplot_comp , 'T'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Temperature',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'T2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var3=u_var3.*u_var2;
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)));
elseif (strcmp(myplot_comp , 'dP'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
     u_var=u_var-T0;
elseif (strcmp(myplot_comp , 'delrho'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],0,spm);
    len2=size(x);
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    len1=size(x1);

    stp1=1;
    stp2=1;
    if len1(1)>len2(1)
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'delP'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],0,spm);
    len2=size(x);
        [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    len1=size(x1);
    stp1=1;
    stp2=1;
    if len1(1)>len2(1)
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'delu'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],0,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],0,spm);
    u_var2=u_var2./u_var;
    len2=size(x);
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    u_var=u_var3./u_var;
    len1=size(x1);
    stp1=1;
    stp2=1;
    if len1(1)>len2(1)
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'delR'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],0,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],0,spm);
    u_var2=u_var2./u_var;
    u_var2=(1+myAt-2*myAt*u_var2)/(1-myAt^2);
    len2=size(x);
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var3./u_var;
    u_var=(1+myAt-2*myAt*u_var)/(1-myAt^2);
    len1=size(x1);
    stp1=1;
    stp2=1;
    if len1(1)>len2(1)
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'delY'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],0,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],0,spm);
    u_var2=u_var2./u_var;
    len2=size(x);
    [u_var,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x1,y1,z1,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var3./u_var;
    len1=size(x1);
    stp1=1;
    stp2=1;
    if len1(1)>len2(1)
       stp1=round(len1(1)/len2(1));
    else
       stp2=round(len2(1)/len1(1));
       x=x1;
       y=y1;
       z=z1;
    end
    u_var=u_var(1:stp1:end,1:stp1:end)-u_var2(1:stp2:end,1:stp2:end);
elseif (strcmp(myplot_comp , 'R'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var2=u_var2./u_var;
    u_var=(1+myAt-2*myAt*u_var2)/(1-myAt^2);
elseif (strcmp(myplot_comp , 'rhoR'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var2=u_var2./u_var;
    u_var=u_var.*(1+myAt-2*myAt*u_var2)/(1-myAt^2);
elseif (strcmp(myplot_comp , 'lnrhoR'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var2=u_var2./u_var;
    u_var=log(u_var.*(1+myAt-2*myAt*u_var2)/(1-myAt^2));
elseif (strcmp(myplot_comp , 'lnrho'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=log(u_var);
elseif (strcmp(myplot_comp , 'Mach'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    u_var=u_var3./sqrt(u_var*1.4.*u_var2);
elseif (strcmp(myplot_comp , 'Mach_glob'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    u_var=u_var3./u_var * 1.2 * sqrt(0.5/1.4);

elseif (strcmp(myplot_comp , 'dT'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var3,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)))-T0;
elseif (strcmp(myplot_comp , 'dlnPdxout'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'dPdx',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'dPdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'dPdx',[j_min,j_max],station_num,spm);
    %[u_var2,x,y,z,nx,ny,nz,dim,time] ...
    %    =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    %u_var = u_var .* u_var2;
elseif (strcmp(myplot_comp , 'buoy'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Buoy',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'bdcod'))
    [du_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'dPdx',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=-(du_var+u_var/Fr^2);
    Fr^2
    pause
elseif (strcmp(myplot_comp , 'bdmat'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    du_var=u_var;
    if dim==2
        du_var(:,2:end)  =(u_var(:,2:end)  -u_var(:,1:end-1)  )/(x(2)-x(1));
        du_var(:,1) = du_var(:,2);
    else
        du_var(:,2:end,:)=(u_var(:,2:end,:)-u_var(:,1:end-1,:))/(x(2)-x(1));
        du_var(:,1,:) = du_var(:,2,:);
    end
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var=-(du_var+u_var);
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
elseif (strcmp(myplot_comp , 'u2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'v2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'w2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'e'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'E_Total',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'Y2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'Y'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'mu'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Density',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_X-Mom',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'mv'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Density',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Y-Mom',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'mw'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Density',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Z-Mom',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'me'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Density',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_E',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'mY'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Density',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Mean_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
elseif (strcmp(myplot_comp , 'X'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
    u_var=1.0./(1.0-(1.0+myAt)./(1.0-myAt)*(1.0-1.0./u_var));
elseif (strcmp(myplot_comp , 'X2'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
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
elseif (strcmp(myplot_comp , 'mask'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'ReMask',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'dom'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'MyDomain',[j_min,j_max],station_num,spm);
elseif (strcmp(myplot_comp , 'dlnRdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = u_var./u_var2;
    u_var=log((1+myAt-2*myAt*u_var)/(1-myAt^2))/Re/Sc;
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);
elseif (strcmp(myplot_comp , 'dlnPdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
    u_var = log(u_var);
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);
elseif (strcmp(myplot_comp , 'dlnrhodx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = log(u_var);
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);   
elseif (strcmp(myplot_comp , 'dlnrhoRdx'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],0,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],0,spm);
    u_var2=u_var2./u_var;
    u_var=log(u_var.*(1+myAt-2*myAt*u_var2)/(1-myAt^2)); 
 
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);   
elseif (strcmp(myplot_comp , 'dlnrhodxmgRT'))
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var2 = u_var2./u_var;
    u_var2=1/T0./((1+myAt-2*myAt*u_var2)/(1-myAt^2));
    
    u_var = log(u_var);
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);
   
    u_var = u_var+u_var2;
elseif (strcmp(myplot_comp , 'dlnRdxmu'))
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
    u_var3=u_var2./u_var;
    
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    u_var = u_var./u_var2;
    u_var=log((1+myAt-2*myAt*u_var)/(1-myAt^2))/Re/Sc;
    u_var(:,3:end-2) = (u_var(:,1:end-4)/6 - 4/3*u_var(:,2:end-3) + 4/3*u_var(:,4:end-1) - u_var(:,5:end)/6)/2/(x(2)-x(1));
    u_var(:,1) = u_var(:,3);
    u_var(:,2) = u_var(:,3);
    u_var(:,end-1) = u_var(:,end-2);
    u_var(:,end)   = u_var(:,end-2);

    u_var=u_var-u_var3;   
else
    cd('mfiles')
    stop
end
cd('mfiles')


u_tmp=u_var;
Ly=max(y)-min(y);
yfrac=1.0-yshift/Ly;
yind=min(   max(   round((length(y))*yfrac)     ,1)    ,length(y));
u_var(1:length(y)-yind,:)=u_tmp(yind:end-1,:);
u_var(length(y)-yind+1:end,:)=u_tmp(1:yind,:);

if numsits==2 && sit==1
    len_1=size(x);
    x_1=x;
    y_1=y;
    z_1=z;
    
    u_var_1=u_var;
    file=strcat(filebase2,'.')
    cd(local_dir)
    station_num=iter2;
    if sidebyside==1
        myplot_comp=oth_comp;
    end
end

if numsits==2 && sit==2
    if sidebyside==0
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
    end
end
length(u_var(:))
    sqrt(sum((u_var(:) - sum(u_var(:))/length(u_var(:))).^2)/length(u_var(:)))
    pause
end

if numsits==2
    maxval1=max(u_var_1(:))
    minval1=min(u_var_1(:))
    aveval1=sum(u_var_1(:))/length(u_var_1(:))
end 

maxval=max(u_var(:))
minval=min(u_var(:))
aveval=sum(u_var(:))/length(u_var(:))

liney=0;
if abs(numlines)>=1000 && abs(numlines)<1000000
    liney=1;
    numlines=numlines/1000;
end
if abs(numlines)>=1000000 && abs(numlines)<1000000000
    liney=2;
    numlines=numlines/1000000;
end    
    
    maxcol=0.8;
    numcolorints=ceil((abs(numlines)-1)/6);
    rgbarray=zeros(numcolorints*6+1,3);
    rgbarray(1,:)=[0 0 0];
    for i=1:numcolorints
        curval=(numcolorints-i+1)/numcolorints*maxcol;
        rgbarray((i-1)*6+2,:)=[0 0 curval];
        rgbarray((i-1)*6+3,:)=[0 curval 0];
        rgbarray((i-1)*6+4,:)=[curval 0 0];
        rgbarray((i-1)*6+5,:)=[0 curval curval];
        rgbarray((i-1)*6+6,:)=[curval 0 curval];
        rgbarray((i-1)*6+7,:)=[curval curval 0];
    end
    szs=4:-2/abs(numlines):2;
        
if abs(numlines)>1 && (liney==0 || liney==1)
    if (opfigs==1)
        figure
    end
  if sidebyside==1
      subplot(2,1,1)
  end
    for j=1:abs(numlines)
        yind=min(max(round((length(y)-1)/(abs(numlines)-1)*(j-1))+1,1),length(y));
        centerline=y(yind);
        plot(x,u_var(yind,:,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('y=',num2str(centerline));
        forleg(1:length(tempstr),j)=tempstr;
        hold on
            if(j==70)
                format long
                myu = u_var(yind,390:400,1)
            end
    end
    set(gca,'xlim',[min(x(:))+xoffset max(x(:))-xoffset])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    title([intitle,' profile at time ', num2str(time,'%8.3f')],'FontSize',18)
    legend(forleg','Location','BestOutside')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase,'_ylines_',myplot_comp,'_',num2str(iter),'.fig');
    if saveit==1
        saveas(gcf,curstr)
    end
    
    if sidebyside==1
        subplot(2,1,2)
        for j=1:abs(numlines)
            yind=min(max(round((length(y_1)-1)/(abs(numlines)-1)*(j-1))+1,1),length(y_1));
            centerline=y_1(yind);
            plot(x_1,u_var_1(yind,:,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
            tempstr=strcat('y=',num2str(centerline));
            forleg(1:length(tempstr),j)=tempstr;
            hold on
            if(j==70)
                format long
                myu_1 = u_var_1(yind,390:400,1)
            end
        end
        set(gca,'xlim',[min(x_1(:))+xoffset max(x_1(:))-xoffset])
        if clo<chi
            set(gca,'ylim',[clo chi])
        end
        title([intitle,' profile at time ', num2str(time,'%8.3f')],'FontSize',18)
        legend(forleg','Location','BestOutside')
        set(gca,'FontSize',16)
        hold off
        curstr=strcat('plots/',filebase,'_ylines_',myplot_comp,'_',num2str(iter),'.fig');
        if saveit==1
            saveas(gcf,curstr)
        end
    end
end

%myu-myu_1

Lx=max(x)-min(x);
intfrac=1.0-2.0*xoffset/Lx;

if abs(numlines) > 1 && (liney==0 || liney==2)
    if (opfigs==1)
        figure
    end
    if sidebyside==1
        subplot(2,1,1)
    end
    for j=1:abs(numlines)
        xind=min(max(round((length(x)-1)*intfrac/(abs(numlines)-1)*(j-1))+1+round(xoffset/Lx*(length(x)-1)),1),length(x));
        centerline=x(xind);
        plot(y,u_var(:,xind,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('x=',num2str(centerline));
        forleg2(1:length(tempstr),j)=tempstr;
        hold on
    end
    set(gca,'xlim',[min(y(:)) max(y(:))])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    title([intitle,' profile at time ',num2str(time,'%8.3f')],'FontSize',18)
    legend(forleg2','Location','BestOutside')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase,'_xlines_',myplot_comp,'_',num2str(iter),'.fig');
    if saveit==1
        saveas(gcf,curstr)
    end
end

if sidebyside==1
subplot(2,1,2)
Lx_1=max(x_1)-min(x_1);
intfrac_1=1.0-2.0*xoffset/Lx_1;
if abs(numlines) > 1 && (liney==0 || liney==2)
    for j=1:abs(numlines)
        xind=min(max(round((length(x_1)-1)*intfrac_1/(abs(numlines)-1)*(j-1))+1+round(xoffset/Lx_1*(length(x_1)-1)),1),length(x_1));
        centerline=x_1(xind);
        plot(y_1,u_var_1(:,xind,1),'Color',rgbarray(j,:),'LineWidth',szs(j))
        tempstr=strcat('x=',num2str(centerline));
        forleg2(1:length(tempstr),j)=tempstr;
        hold on
    end
    set(gca,'xlim',[min(y_1(:)) max(y_1(:))])
    if clo<chi
        set(gca,'ylim',[clo chi])
    end
    title([intitle,' profile at time ',num2str(time,'%8.3f')],'FontSize',18)
    legend(forleg2','Location','BestOutside')
    set(gca,'FontSize',16)
    hold off
    curstr=strcat('plots/',filebase,'_xlines_',myplot_comp,'_',num2str(iter),'.fig');
    if saveit==1
        saveas(gcf,curstr)
    end
end
end

if numlines>-1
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
    ymax=2*ymax-ymin;
    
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
    zmin=min(min(min(u_var)));
    zmax=max(max(max(u_var)));
    if clo<chi
        zmin=clo;
        zmax=chi;
    end
     
    if sidebyside==1   
            
        xmin_1=min(x_1)+xoffset;
        xmax_1=max(x_1)-xoffset;
        ymin_1=min(y_1);
        ymax_1=max(y_1);
        ymax_1=2*ymax_1-ymin_1;
        
        if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
            zmin_1=min(min(min(u_var_1)));
            zmax_1=max(max(max(u_var_1)));
        else
            zmin_1=min(min(u_var_1));
            zmax_1=max(max(u_var_1));
        end
        if clo<chi
            zmin_1=clo;
            zmax_1=chi;
        end
    end   
    
    if (opfigs==1)
        figure
    end
   % subplot(1,2,1)
    for zslice = 1:nz
%        set(cla,'nextplot','replace')
%        clf;
%        l1=0.1;b1=0.1;w1=0.75;h1=0.75;
%        ax1 = axes('position',[l1,b1,w1,h1]);
        if sidebyside==1 
            subplot(1,2,1)
        end
        if docont==1
            mycontourf(y,x,u_var(:,:,zslice)',20);
            hold on
            mycontourf(y+max(y(:)),x,u_var(:,:,zslice)',20);
            hold off
        else
            surface(y,x,u_var(:,:,zslice)');
            hold on
            surface(y+max(y(:)),x,u_var(:,:,zslice)');
            hold off
            shading interp;
        end
        view(az,el);
        if zmin==zmax
            zmin=zmax-1
        end
        caxis([zmin zmax]);
        set(gcf,'renderer','zbuffer');
        minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
        if dim==2
            minlen=min((xmax-xmin),(ymax-ymin));
        end
        yasp=min((ymax-ymin)/minlen,maxrat);
        xasp=min((xmax-xmin)/minlen,maxrat);
        zasp=min((zmax-zmin)/minlen,maxrat);
        set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
        set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
  %      set(gca,'FontSize',16)
  %      colorbar;
        colorbar('location','southoutside')
  %      colorbar('vert','FontSize',12);
        zlabel('solution')
        if( nz ~= 1 )
            title(['Solution, zSlice =' , num2str(zslice) ])
            fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
        else
  %          title([intitle,' at time ', num2str(time,'%8.3f')],'FontSize',18)
        end
        set(gca,'clim',[zmin,zmax])
        
        if sidebyside==1 
            subplot(1,2,2)
            if docont==1
                mycontourf(y_1,x_1,u_var_1(:,:,zslice)',20);
                hold on
                mycontourf(y_1+max(y_1(:)),x_1,u_var_1(:,:,zslice)',20);
                hold off
            else
                surface(y_1,x_1,u_var_1(:,:,zslice)');
                hold on
                surface(y_1+max(y_1(:)),x_1,u_var_1(:,:,zslice)');
                hold off
                shading interp;
            end
            view(az,el);
            if zmin_1==zmax_1
                zmin_1=zmax_1-1
            end
            caxis([zmin_1 zmax_1]);
            set(gcf,'renderer','zbuffer');
            minlen_1=min(min((xmax_1-xmin_1),(ymax_1-ymin_1)),(zmax_1-zmin_1));
            if dim==2
                minlen_1=min((xmax_1-xmin_1),(ymax_1-ymin_1));
            end
            yasp_1=min((ymax_1-ymin_1)/minlen_1,maxrat);
            xasp_1=min((xmax_1-xmin_1)/minlen_1,maxrat);
            zasp_1=min((zmax_1-zmin_1)/minlen_1,maxrat);
            set(gca,'PlotBoxAspectRatio',[yasp_1,xasp_1,zasp_1])
            set(gca,'xlim',[ymin_1,ymax_1],'ylim',[xmin_1,xmax_1],'zlim',[zmin_1,zmax_1]);
    %      set(gca,'FontSize',16)
    %      colorbar;
            colorbar('location','southoutside')
    %      colorbar('vert','FontSize',12);
            zlabel('solution')
            if( nz ~= 1 )
                title(['Solution, zSlice =' , num2str(zslice) ])
                fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
            else
    %          title([intitle,' at time ', num2str(time,'%8.3f')],'FontSize',18)
            end
            set(gca,'clim',[zmin_1,zmax_1])
        end
        
        
        if( nz ~= 1 )
            pause;
        end
%        if (strcmp(myplot_comp , 'myvort'))
%            vor_pal
%        end
    end
 %   title([intitle,' at time ', num2str(time,'%8.3f')],'FontSize',18)
    
    hold off
    
    if clo<chi
        caxis([clo chi])
    end
    curstr=strcat('plots/',filebase,'_',myplot_comp,'_',num2str(iter),'.fig');
    if saveit==1
        saveas(gcf,curstr)
    end
    %curstr=strcat('plots/',filebase,'_',myplot_comp,'_',num2str(iter),'.tif');
    %if saveit==1
    %    saveas(gcf,curstr)
    %end
    if justsave == 1
        close all
        close all hidden
    end
    
end

minval=min(u_var(:));
maxval=max(u_var(:));
aveval=sum(u_var(:))/length(u_var(:))

disp('minval=')
disp(min(u_var(:)))
disp('maxval=')
disp(max(u_var(:)))

if (dogrid==1)
    if (opfigs==1)
        figure
    end
    if sidebyside==1
        subplot(1,2,2)
    end
    showgrid(1,xoffset,yshift,maxrat,20,0:15,0,saveit,spm1,usehighiter,filebase,iter)
    if sidebyside==1
        subplot(1,2,1)
        showgrid(0,xoffset,yshift,maxrat,20,0:15,0,saveit,spm2,usehighiter,filebase2,iter2)        
    end
end
