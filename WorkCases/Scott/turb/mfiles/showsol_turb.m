function showsol_turb(clo,chi,opfigs,saveit,intitle,dogrid,sidebyside,slicenum2,spm2,oth_comp,filebase2,iter2,slicenum1,spm1,myplot_comp,filebase,iter)

if opfigs
    close all
    close all hidden
end

xoffset=0.0;
yshift=0.0;

myAt=0.5;
mydelp=0.01;
Re=5000;
Fr=1;
Sc=1;
Pra=1;
gamma1=1.4;
gamma2=1.4;
Ma=1.0;
T0=1/Ma^2;

docont=1;

np=128;

myAt=myAt/(1.0-2.0*mydelp);
file=strcat(filebase,'.')
if intitle == 0
    intitle=myplot_comp;
end

R1=1/(1+myAt);
R2=1/(1-myAt);
cp1=gamma1*R1/(gamma1-1);
cp2=gamma2*R2/(gamma2-1);

justsave=0;

local_dir = pwd;
if isunix
    pl = '/';
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl '..' pl 'post_process'];

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)


eps=0.0;
plot_type = 'surf';
j_range=[0 20];
bounds=[0];
az=0;
el=90;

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
    elseif (strcmp(myplot_comp , 'T'))
        [u_var,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
        [u_var3,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
        u_var=u_var./(u_var2/(1.0-myAt)-u_var3*(2.0*myAt/(1.0-myAt^2)));
    elseif (strcmp(myplot_comp , 'temp'))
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
            =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
        u_var = u_var.^2 + u_var2.^2;
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
        u_var = u_var + u_var2.^2;
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
        u_var=u_var./u_var2;
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
        u_var=sqrt(u_var./u_var2);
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
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Pressure',[j_min,j_max],station_num,spm);
        u_var = u_var .* u_var2;
    elseif (strcmp(myplot_comp , 'buoy'))
        [u_var,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Buoy',[j_min,j_max],station_num,spm);
    elseif (strcmp(myplot_comp , 'bdcod'))
        [du_var,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'dPdx',[j_min,j_max],station_num,spm);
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
        [v3,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
        u_var=((u_var2./u_var).^2+(v2./u_var).^2+(v3./u_var).^2)/2.0;
    elseif (strcmp(myplot_comp , 'rhoKE'))
        [u_var,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
        [u_var2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'X-Momentum',[j_min,j_max],station_num,spm);
        [v2,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Y-Momentum',[j_min,j_max],station_num,spm);
        [v3,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'Z-Momentum',[j_min,j_max],station_num,spm);
        u_var=u_var.*((u_var2./u_var).^2+(v2./u_var).^2+(v3./u_var).^2)/2.0;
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
        maxval=max(u_var(:));
        minval=min(u_var(:));
        u_var=floor((u_var-minval)/((maxval-minval)/np));
    else
        cd('mfiles')
        stop
    end
    cd('mfiles')
    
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
            u_var=u_var_1(1:stp1:end,1:stp1:end,1:stp1:end)-u_var(1:stp2:end,1:stp2:end,1:stp2:end);
        end
    end
    
    nz1=nz;
end

if numsits==2
    maxval1=max(u_var_1(:))
    minval1=min(u_var_1(:))
    aveval1=sum(u_var_1(:))/length(u_var_1(:))
end

maxval=max(u_var(:))
minval=min(u_var(:))
aveval=sum(u_var(:))/length(u_var(:))

fprintf('time = %12.8f\n', time);     % 6/7/07 addition

if ( dim == 2 )&((strcmp(plot_type,'isosurface'))|(strcmp(plot_type,'slice')))
    plot_type = 'surf';
end

fprintf(1,'size(u_var) =');
disp(size(u_var));
fprintf(1,'nz = %d\n',nz)

xmin=min(x);
xmax=max(x);
ymin=min(y);
ymax=max(y);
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
if clo<chi
    zmin=clo;
    zmax=chi;
end

if sidebyside==1
    xmin_1=min(x_1);
    xmax_1=max(x_1);
    ymin_1=min(y_1);
    ymax_1=max(y_1);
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

slicenum=max(slicenum1,slicenum2);
if iter2<0
    slicenum=slicenum1;
end
sweeps=nz*4;
if nz==1 || slicenum>=0
    sweeps=1;
end

for myzslice = 1:sweeps
    zslice=mod(myzslice-1,nz1-1)+1;
    if slicenum>=0
        zslice=slicenum1+1;
    end
    set(cla,'nextplot','replace')
    if sidebyside==1
        subplot(1,2,1)
    end
    if docont==1
        mycontourf(x,y,u_var(:,:,zslice));
    else
        surface(x,y,u_var(:,:,zslice));
        shading interp;
    end
    view(az,el);
    if zmin==zmax
        zmin=zmax-1;
    end
    caxis([zmin zmax]);
    set(gcf,'renderer','zbuffer');
    set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
    colorbar
    zlabel('solution')
    if( nz ~= 1 )
        %title(['Solution, zSlice =' , num2str(zslice) ])
        %fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
    end
    set(gca,'clim',[zmin,zmax])
    
    if sidebyside==1
        zslice=mod(myzslice-1,nz1-1)+1;
        if slicenum>=0
            zslice=slicenum2+1;
        end
        
        subplot(1,2,2)
        if docont==1
            mycontourf(x_1,y_1,u_var_1(:,:,zslice));
        else
            surface(x_1,y_1,u_var_1(:,:,zslice));
            shading interp;
        end
        view(az,el);
        if zmin_1==zmax_1
            zmin_1=zmax_1-1
        end
        caxis([zmin_1 zmax_1]);
        set(gcf,'renderer','zbuffer');
        set(gca,'xlim',[xmin_1,xmax_1],'ylim',[ymin_1,ymax_1],'zlim',[zmin_1,zmax_1]);
        colorbar
        zlabel('solution')
        if( nz ~= 1 )
            %title(['Solution, zSlice =' , num2str(zslice) ])
            %fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
        end
        set(gca,'clim',[zmin_1,zmax_1])
    end
    
    if( sweeps ~= 1 )
        pause(0.01);
        myzslice
        %pause;
    end
    %set(gca,'FontSize',16)
end

hold off

if clo<chi
    caxis([clo chi])
end
curstr=strcat('plots/',filebase,'_',myplot_comp,'_',num2str(iter),'.fig');
if saveit==1
    saveas(gcf,curstr)
end
if justsave == 1
    close all
    close all hidden
end

if (dogrid==1)
    if (opfigs==1)
        figure
    end
    if sidebyside==1
        subplot(1,2,2)
    end
    showgrid_turb(0,20,0:15,0,saveit,spm1,zslice,filebase,iter)
    if sidebyside==1
        subplot(1,2,1)
        showgrid_turb(0,20,0:15,0,saveit,spm2,zslice,filebase2,iter2)
    end
end


