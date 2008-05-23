%function out = showme3D(fileName, figType, plotType, varName, time)
function [x,y,Yscal]=showme3D_PDF_Y(iter,file,plotparam,LW,Nbins,myAt,delp)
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

%
%



% function pl = c_wlt_3d(file,j_range,eps,bounds,fig_type,plot_type,obstacle,az,el,slev,plot_comp,station_num,fignum,x0,n0)





%for iter=1:31



global mrkcl mrksz
mrkcl = [1,0,0]
mrksz = 1

%figure(1) 

%iter=100

%file='rt_DIFF.'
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

rho=u(1:end-1,1:end-1,1:end-1);
averho=sum(rho(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxrho=max(rho(:))
minrho=min(rho(:))

plot_component='Species_Scalar_1'


  [u,x,y,z,nx,ny,nz,dim,tm] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);
cd('mfiles')
  Ysc=u(1:end-1,1:end-1,1:end-1)./rho;
aveYsc=sum(Ysc(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxYsc=max(Ysc(:))
minYsc=min(Ysc(:))
rhoYsc=u(1:end-1,1:end-1,1:end-1);
averhoYsc=sum(rhoYsc(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxrhoYsc=max(rhoYsc(:))
minrhoYsc=min(rhoYsc(:))

iter1=0;
iter2=0;
itermid=0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            if rho(i,j,k)>averho
               iter1=iter1+1;
            %   rho1(iter1)=rho(i,j,k);
            elseif rho(i,j,k)<averho
               iter2=iter2+1;
             %  rho2(iter2)=rho(i,j,k);
            else 
               itermid=itermid+1;
            end
        end
    end
end

rho1=zeros(1,iter1);
rho2=zeros(1,iter2);
iter1=0;
iter2=0;
itermid=0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            if rho(i,j,k)>averho
               iter1=iter1+1;
               rho1(iter1)=rho(i,j,k);
            elseif rho(i,j,k)<averho
               iter2=iter2+1;
               rho2(iter2)=rho(i,j,k);
            else
               itermid=itermid+1;
            end
        end
    end
end


iter1
iter2
itermid
averho1=sum(rho1(:))/iter1
averho2=sum(rho2(:))/iter2
rms1=sqrt(sum((rho1(:)-averho1).^2)/iter1)
rms2=sqrt(sum((rho2(:)-averho2).^2)/iter2)
maxdrho1=max(abs(rho1(:)-averho1))
maxdrho2=max(abs(rho2(:)-averho2))


%pause



At=myAt/(1-2*delp);
%Ysc=Ysc/(1+At)./(Ysc*(1/(1+At)-1/(1-At))+1/(1-At));

rhoR=rho(:).*(Ysc(:)*(1/(1+At)-1/(1-At))+1/(1-At));
maxrhoR=max(rhoR(:));
minrhoR=min(rhoR(:));
averhoR=sum(rhoR(:))/length(rhoR(:));
varrhoR=sum((rhoR(:)-averhoR).^2)/length(rhoR(:))

Ysc=(1-At^2)./(1+At-2*At*Ysc);

%sma=min(Ysc(:)) ;
%bga=max(Ysc(:)) ;
%smb=min(rho(:)) ;
%bgb=max(rho(:)) ;

%Ysc=(Ysc-sma)/(bga-sma)*(bgb-smb)+smb;

myaverhoR=((1+At)*averho-2*At*averhoYsc)/(1-At^2);
Ysc=Ysc*myaverhoR;

%figure(1)
subplot(2,2,1)
Yscal=rho;
aveY=sum(Yscal(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxY=max(Yscal(:))
[minY,inds]=min(Yscal(:))
%Nbins=101;
midway=0.5;
bins=zeros(Nbins,1);
avalu=min(min(Yscal(:)),min(Ysc(:)));
bvalu=max(max(Yscal(:)),max(Ysc(:)));
dell=(bvalu-avalu)/(Nbins)
xvals=(avalu:dell:bvalu)+dell/2.0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            indx=ceil((Yscal(i,j,k)-avalu)/dell);
            if indx==0
               indx=1; 
            end
            if indx>Nbins
               indx=Nbins;
            end
            bins(indx)=bins(indx)+1;
        end
    end
end
avalu
bvalu
minbin=min(bins)
maxbin=max(bins)
bins=bins/dell/length(Yscal(:));
myplotparam=strcat(plotparam,'x-');
semilogy(xvals(1:end-1),bins,plotparam,'LineWidth',LW,'MarkerSize',10)
%xvals
%bins
title('rho','FontSize',18)
hold on

Yscal=Ysc;
%aveY=sum(Yscal(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
%maxY=max(Yscal(:))
%[minY,inds]=min(Yscal(:))
%Nbins=101;
midway=0.5;
bins=zeros(Nbins,1);
%avalu=min(Yscal(:));
%bvalu=max(Yscal(:));
%dell=(bvalu-avalu)/(Nbins)
%xvals=(avalu:dell:bvalu)+dell/2.0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            indx=ceil((Yscal(i,j,k)-avalu)/dell);
            if indx==0
               indx=1; 
            end
            if indx>Nbins
               indx=Nbins;
            end
            bins(indx)=bins(indx)+1;
        end
    end
end
avalu
bvalu
minbin=min(bins)
maxbin=max(bins)
bins=bins/dell/length(Yscal(:));
semilogy(xvals(1:end-1),bins,'b','LineWidth',2)
%xvals
%bins
legend('computational rho', 'incompressible case rho')

hold off
Yscal=rho;
%f=1.01./(1.111-0.5*xvals(1:end-1));
%another=bins'.*(1.111-0.2*xvals(1:end-1)).^2/1.01;



%figure(10)
%plot(f,another)


%surf(x(1:end-1),y(1:end-1),Yscal(:,:,5))
%midway=0.0;
%figure(2)
%bins(:)=0;
%dYscal=fftn(Yscal);
%kvals=[0:(nx-1)/2 ((nx-1)/2-1):-1:1]/((nx-1)/2);
%for l=1:(nx-1)
%   dYscal(l,:,:)=dYscal(l,:,:)*i*kvals(l);
%end
%dYscals=ifftn(dYscal);
%avalu=midway-max(midway-min(dYscals(:))   , max(dYscals(:))-midway   );
%bvalu=midway+max(midway-min(dYscals(:))   , max(dYscals(:))-midway   ) ;
%dell=(bvalu-avalu)/(Nbins);
%xvals=(avalu:dell:bvalu)+dell/2.0;
%for i=1:length(x)-1
%    for j=1:length(y)-1
%        for k=1:length(z)-1
%            indx=ceil((dYscals(i,j,k)-avalu)/dell);
%%            if indx==0
 %              indx=1;
 %           end
 %           if indx>Nbins
%               indx=Nbins;
%            end
%            bins(indx)=bins(indx)+1;
%        end
%    end
%end
%avalu
%bvalu
%minbin=min(bins)
%maxbin=max(bins)
%bins=bins/dell/length(Yscal(:));
%semilogy(xvals(1:end-1),bins)
dYscals=Yscal;
dYscals(:,:,:)=0.0;
midway=0.0;
%figure(2)
subplot(2,2,2)
bins(:)=0;
delx=2*pi/(length(x)-1);
dYscals(2:length(x)-2,:,:)=(Yscal(3:length(x)-1,:,:)-Yscal(1:length(x)-3,:,:))/2/delx;
dYscals(1,:,:)=(Yscal(2,:,:)-Yscal(length(x)-1,:,:))/2/delx;
dYscals(length(x)-1,:,:)=(Yscal(1,:,:)-Yscal(length(x)-2,:,:))/2/delx;
avalu=min(dYscals(:));
bvalu=max(dYscals(:));
dell=(bvalu-avalu)/(Nbins);
xvals=(avalu:dell:bvalu)+dell/2.0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            indx=ceil((dYscals(i,j,k)-avalu)/dell);
            if indx==0
               indx=1;
            end
            if indx>Nbins
               indx=Nbins;
            end
            bins(indx)=bins(indx)+1;
        end
    end
end
avalu
bvalu
minbin=min(bins)
maxbin=max(bins)
bins=bins/dell/length(Yscal(:));
semilogy(xvals(1:end-1),bins,plotparam,'LineWidth',LW)
title('d(rho)/dx','FontSize',18)
%plot(xvals(1:end-1),bins)


dYscals(:,:,:)=0.0;
midway=0.0;
%figure(3)
subplot(2,2,3)
bins(:)=0;
dely=2*pi/(length(y)-1);
dYscals(:,2:length(y)-2,:)=(Yscal(:,3:length(y)-1,:)-Yscal(:,1:length(y)-3,:))/2/dely;
dYscals(:,1,:)=(Yscal(:,2,:)-Yscal(:,length(y)-1,:))/2/dely;
dYscals(:,length(y)-1,:)=(Yscal(:,1,:)-Yscal(:,length(y)-2,:))/2/dely;
avalu=min(dYscals(:));
bvalu=max(dYscals(:));
dell=(bvalu-avalu)/(Nbins);
xvals=(avalu:dell:bvalu)+dell/2.0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            indx=ceil((dYscals(i,j,k)-avalu)/dell);
            if indx==0
               indx=1;
            end
            if indx>Nbins
               indx=Nbins;
            end
            bins(indx)=bins(indx)+1;
        end
    end
end
avalu
bvalu
minbin=min(bins)
maxbin=max(bins)
bins=bins/dell/length(Yscal(:));
semilogy(xvals(1:end-1),bins,plotparam,'LineWidth',LW)
title('d(rho)/dy','FontSize',18)
%plot(xvals(1:end-1),bins)


dYscals(:,:,:)=0.0;
midway=0.0;
%figure(4)
subplot(2,2,4)
bins(:)=0;
delz=2*pi/(length(z)-1);
dYscals(:,:,2:length(z)-2)=(Yscal(:,:,3:length(z)-1)-Yscal(:,:,1:length(z)-3))/2/delz;
dYscals(:,:,1)=(Yscal(:,:,2)-Yscal(:,:,length(z)-1))/2/delz;
dYscals(:,:,length(z)-1)=(Yscal(:,:,1)-Yscal(:,:,length(z)-2))/2/delz;
avalu=min(dYscals(:));
bvalu=max(dYscals(:));
dell=(bvalu-avalu)/(Nbins);
xvals=(avalu:dell:bvalu)+dell/2.0;
for i=1:length(x)-1
    for j=1:length(y)-1
        for k=1:length(z)-1
            indx=ceil((dYscals(i,j,k)-avalu)/dell);
            if indx==0
               indx=1;
            end
            if indx>Nbins
               indx=Nbins;
            end
            bins(indx)=bins(indx)+1;
        end
    end
end
avalu
bvalu
minbin=min(bins)
maxbin=max(bins)
bins=bins/dell/length(Yscal(:));
semilogy(xvals(1:end-1),bins,plotparam,'LineWidth',LW)
title('d(rho)/dz','FontSize',18)
%plot(xvals(1:end-1),bins)


aveY
maxY
minY
inds
zloc=floor(inds/64^2)
yloc=floor((inds-(zloc)*64^2)/64)
xloc=inds-(zloc)*64^2-(yloc)*64-1
%Yscal(xloc+1,yloc+1,zloc+1)

%figure(3)
%bins(:)=0;
%dYscal=fftn(Yscal);
%kvals=[0:(ny-1)/2 ((ny-1)/2-1):-1:1]/((ny-1)/2);
%for l=1:(ny-1)
%   dYscal(:,l,:)=dYscal(:,l,:)*i*kvals(l);
%end
%dYscals=ifftn(dYscal);
%avalu=midway-max(midway-min(dYscals(:))   , max(dYscals(:))-midway   );
%bvalu=midway+max(midway-min(dYscals(:))   , max(dYscals(:))-midway   ) ;
%dell=(bvalu-avalu)/(Nbins);
%xvals=(avalu:dell:bvalu)+dell/2.0;
%for i=1:length(x)-1
%    for j=1:length(y)-1
%        for k=1:length(z)-1
%            indx=ceil((dYscals(i,j,k)-avalu)/dell);
%            if indx==0
%               indx=1;
%            end
%            if indx>Nbins
%               indx=Nbins;
%            end
%            bins(indx)=bins(indx)+1;
%        end
%    end
%end
%avalu
%bvalu
%minbin=min(bins)
%maxbin=max(bins)
%bins=bins/dell/length(Yscal(:));
%semilogy(xvals(1:end-1),bins)


%figure(4)
%bins(:)=0;
%dYscal=fftn(Yscal);
%kvals=[0:(nz-1)/2 ((nz-1)/2-1):-1:1]/((nz-1)/2);
%for l=1:(nz-1)
%   dYscal(:,:,l)=dYscal(:,:,l)*i*kvals(l);
%end
%dYscals=ifftn(dYscal);
%avalu=midway-max(midway-min(dYscals(:))   , max(dYscals(:))-midway   );
%bvalu=midway+max(midway-min(dYscals(:))   , max(dYscals(:))-midway   ) ;
%dell=(bvalu-avalu)/(Nbins);
%xvals=(avalu:dell:bvalu)+dell/2.0;
%for i=1:length(x)-1
%    for j=1:length(y)-1
%        for k=1:length(z)-1
%            indx=ceil((dYscals(i,j,k)-avalu)/dell);
%            if indx==0
%               indx=1;
%            end
%            if indx>Nbins
%               indx=Nbins;
%            end
%            bins(indx)=bins(indx)+1;
%        end
%    end
%end
%avalu
%bvalu
%minbin=min(bins)
%maxbin=max(bins)
%bins=bins/dell/length(Yscal(:));
%semilogy(xvals(1:end-1),bins)

maxrhoR
minrhoR
averhoR
myaverhoR
varrhoR

end
