function [x,y,Yscal]=showme3D_PDF_Y(iter,file,plotparam,LW,Nbins)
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

% plot output from poisson_3d.out
%
%
% args
%    file       output file name
%    j_range    = [j_min j_max] (range of levels to plot )
%    eps        plot only valuse > eps (if<0  percent of wlt coeff. range)
%    bounds     = [xmin xmax ymin ymax zmin zmax] plot within bounds
%    fig_type   'coeff' = plot wlt coefficents, 'grid' = plot grid, 'solution' = plot solution
%    plot_type  'surf' = surface plots, 'contour' = contour plots, 'isosurface' = plot isosurface
%               'slice' = sliceomatic
%    obstacle   'none' = no obstacle plot, 'sphere', 'cylinder'
%    az, el     azimuth and elevation for the direction to look at the plot
%    slev       level of isosurface choosed (in % of maximum value)
%    plot_comp ux, uy, uz, wx, wy, wz, magu, magw
%    station_num         station # (ie. the number of the output file
%    fignum     figure number to use for output
%   x0 - coordinate and the slise half thickness, e.g.  x0=[x y z del];
%   n0 - array of vectors normal to the slice planes, e.g. n0=[[0 1 1]' [0 1 -1]'];
global mrkcl mrksz
mrkcl = [1,0,0]
mrksz = 1
eps=0.0
bounds=[0]
plot_component='Density_rho'
j_range= [0 20]
station_num= iter
plot_type = 'surf'
x0=[0 0 0 2]
n0=[[0 1 1]' [0 1 -1]']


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

[u,x,y,z,nx,ny,nz,dim,tm] ...
    =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);

rho1=u(1:end-1,1:end-1,1:end-1);

for myiter=1:3
    if myiter == 1
        plot_component='X-Momentum'
    elseif myiter == 2
        plot_component='Y-Momentum'
    else
        plot_component='Z-Momentum'
    end
    [u,x,y,z,nx,ny,nz,dim,tm] ...
        =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);

    rho=u(1:end-1,1:end-1,1:end-1)./rho1;

    nk=(length(x)-1)/2;
    if myiter == 1
        pspcplot=zeros(ceil(sqrt(3)*nk)+1);        
    end

    frho=abs(fftn(rho))/nk;
    frho(1,:,:)=0;
    frho(:,1,:)=0;
    frho(:,:,1)=0;

    kx(1)=0.0;
    for i=1:nk-1
        kx(i+1)=i;
        kx(2*nk-i+1)=-i;
    end
    kx(nk+1)=nk;

    %frho(1:end,1,1)
    %frho=frho(:,:,:).^2;

    %figure
    %semilogy(frho(1:end,1,1))
    %figure
    %plot(frho(1:end,1,1))

    pspc=zeros(ceil(sqrt(3)*nk)+1);
    num=zeros(ceil(sqrt(3)*nk)+1);
    vol=zeros(ceil(sqrt(3)*nk)+1);
    for ni=0:ceil(sqrt(3.0)*nk)
        lowbnd=ni-0.5;
        if ni==0
            lowbnd=0.0;
        end
        hghbnd=ni+0.5;
        vol(ni+1)=4/3*pi*((hghbnd^3)-(lowbnd^3));
        for i=1:nk+1
            for j=1:nk+1
                for k=1:nk+1
                    kmag=sqrt(kx(i)^2+kx(j)^2+kx(k)^2);
                    if kmag>=lowbnd && kmag<hghbnd
                        pspc(ni+1)=pspc(ni+1)+frho(i,j,k).^2;
                        num(ni+1)=num(ni+1)+1;
                    end
                end
            end
        end
    end
    pspcplot(1:end)=pspcplot(1:end)+pspc(1:end);
end
pspcplot(1:end)=pspcplot(1:end).*vol(1:end)./num(1:end)/2;
    cd('mfiles')
    
figure
plot(0:length(pspc)-1,pspcplot,'r','LineWidth',2)
figure
semilogy(0:length(pspc)-1,pspcplot,'r','LineWidth',2)

%plot_component='Species_Scalar_1'

%  [u,x,y,z,nx,ny,nz,dim,tm] ...
%      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);


end