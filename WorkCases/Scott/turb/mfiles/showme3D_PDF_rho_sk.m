%function out = showme3D(fileName, figType, plotType, varName, time)
function [x,y,Yscal]=showme3D_PDF_Y(iter,file,plotparam,LW,Nbins)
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
spm='p'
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

%if plotem
%c_wlt_3d( ...
%  file  ... %file,
%, j_range ...% j_range,
%, eps ...% eps,
%, bounds...% bounds,
%, 'solution' ...% fig_type,
% , plot_type ...% plot_type,
% , 'none' ...% obstacle,
% , 0 ...% az,
% , 90 ...% el,
% , 0.9 ...% slev,
% , plot_component ...% plot_comp,
% , iter ...% station_num,
% , 1 ...% fignum,
% , x0...% x0,
% , n0 ) % n0 
%pause(0.1)
%end
%end


  [u,x,y,z,nx,ny,nz,dim,tm] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num,spm);

rho=u(1:end-1,1:end-1,1:end-1);
averho=sum(rho(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxrho=max(rho(:))
minrho=min(rho(:))

plot_component='Species_Scalar_1'
8888888888888
%if doall
  [u,x,y,z,nx,ny,nz,dim,tm] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num,spm);
  tm
  cd('mfiles')
%[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax] ...
 %     = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0);

%threshm = 1000;
%x= -1:0.1:1;
%t=.1;
%D=300/2/10^(5/2)%3/(sqrt(10^5)*2);
%Re=1;
%Sc=1;
%c2=D/Re/Sc
%rho=1.0;%28.97/8.31432;
%rho=3.48434989 
%L=2; 
%tnd=t/2*sqrt(10^5)
%uexact=zeros(length(y),length(x));
%u=erf((1/2-x)/sqrt(4*c2*t))-erf((-x)/sqrt(4*c2*t));
%for m=-threshm:threshm
%    uexact(:,1)=uexact(:,1)+1/2*erf(((4*m+1)*1/2-y)/sqrt(4*c2*t))-1/2*erf(((4*m-1)*1/2-y)/sqrt(4*c2*t));
%end
%for i=2:length(x)
%    uexact(:,i) = uexact(:,1);
%end
%figure
%surf(y,x,uexact)
%view(0,90)
%shading interp;
%mycolorbar('vert');
%figure
%surf(y,x,abs(uexact-u))
%view(0,90)
%shading interp;
%mycolorbar('vert');
%if promptme
%t=input('prompt')+t0;
%elseif useit 
%t=0.01*iter+t0;
%end   

%uexact=zeros(length(y),length(x));
%unum=zeros(length(y),length(x));
%err=zeros(length(y),length(x));
%ugrid=zeros(length(ystm),1);
%u=erf((1/2-x)/sqrt(4*c2*t))-erf((-x)/sqrt(4*c2*t));
%for m=-threshm:threshm
%    uexact=uexact+1/2*rho*(erf(((4*m+1)*1/2-y)/sqrt(4*c2*t))-erf(((4*m-1)*1/2-y)/sqrt(4*c2*t)));
%    ugrid=ugrid+1/2*rho*(erf(((4*m+1)*1/2-ystm')/sqrt(4*c2*t))-erf(((4*m-1)*1/2-ystm')/sqrt(4*c2*t)));
%end

%avals=[1 2]
%bvals=[1 2]

%for i=1:length(y)
%for j=1:length(x)
%   unum(i,j)=u(i,j);
%for k=1:length(avals)
%   uexact(i,j)=uexact(i,j)+rho*sin(bvals(k)*y(i))*sin(avals(k)*x(j))*exp(-(bvals(k)^2+avals(k)^2)*c2*t);
%end
%   err(i,j)=abs(uexact(i,j)-unum(i,j));
%end
%end

%rho=u(1:end-1,1:end-1,1:end-1)./rho;
averho=sum(rho(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxrho=max(rho(:))
minrho=min(rho(:))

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





%figure(1)
subplot(2,2,1)
Yscal=rho;
aveY=sum(Yscal(:))/(length(x)-1)/(length(y)-1)/(length(z)-1)
maxY=max(Yscal(:))
[minY,inds]=min(Yscal(:))
%Nbins=101;
midway=0.5;
bins=zeros(Nbins,1);
avalu=min(Yscal(:));
bvalu=max(Yscal(:));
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
plot(xvals(1:end-1),bins,plotparam,'LineWidth',LW)
title('rho','FontSize',18)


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

end
