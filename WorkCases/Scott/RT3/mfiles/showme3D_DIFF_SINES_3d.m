%function out = showme3D(fileName, figType, plotType, varName, time)
function showme3D_DIFF_SINES_3d(iter,file)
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
mrkcl = [1,0,0];
mrksz = 1;

figure(1) 

%iter=100

%file='rt_DIFF.'
eps=0.0 ;
bounds=[0];
plot_component='Species_Scalar_1' ;
j_range= [0 20];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];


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
% if plotem
% c_wlt_3d( ...
%   file  ... %file,
% , j_range ...% j_range,
% , eps ...% eps,
% , bounds...% bounds,
% , 'solution' ...% fig_type,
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
% %pause(0.1)
% %end
% end

%if doall
  [u,x,y,z,nx,ny,nz,dim,tme] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num);
  cd('mfiles')
%[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax] ...
 %     = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0);

%threshm = 1000;
%x= -1:0.1:1;
%t=.1;
D=1;%300/2/10^(5/2)%3/(sqrt(10^5)*2);
Re=1;
Sc=1;
c2=D/Re/Sc;
rho=1;%28.97/8.31432;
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
% if promptme
t=tme;%input('prompt')%+t0
% elseif useit 
% t=0.01*iter+t0;
% end   
% t
uexact=zeros(length(y),length(x),length(z));
unum=zeros(length(y),length(x),length(z));
err=zeros(length(y),length(x),length(z));
%ugrid=zeros(length(ystm),1);
%u=erf((1/2-x)/sqrt(4*c2*t))-erf((-x)/sqrt(4*c2*t));
%for m=-threshm:threshm
%    uexact=uexact+1/2*rho*(erf(((4*m+1)*1/2-y)/sqrt(4*c2*t))-erf(((4*m-1)*1/2-y)/sqrt(4*c2*t)));
%    ugrid=ugrid+1/2*rho*(erf(((4*m+1)*1/2-ystm')/sqrt(4*c2*t))-erf(((4*m-1)*1/2-ystm')/sqrt(4*c2*t)));
%end

avals=[1 2];
bvals=[1 3];
cvals=[1 5];

for i=1:length(y)
    for j=1:length(x)
        for kk=1:length(z)

            unum(i,j,kk)=u(i,j,kk);
            for k=1:length(avals)
%                uexact(i,j,kk)=uexact(i,j,kk)+rho*sin(bvals(k)*y(i))*sin(avals(k)*x(j))*exp(-(bvals(k)^2+avals(k)^2)*c2*t);
                uexact(i,j,kk)=uexact(i,j,kk)+rho*sin(bvals(k)*y(i))*sin(avals(k)*x(j))*sin(cvals(k)*z(kk))*exp(-(bvals(k)^2+avals(k)^2+cvals(k)^2)*c2*t);
            end
            err(i,j,kk)=abs(uexact(i,j,kk)-unum(i,j,kk));
        end
    end
end

% if plotem
% 
%     xmin=min(x);
%     xmax=max(x);
%     ymin=min(y);
%     ymax=max(y);
% 
%     if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
%       zmin=min(min(min(unum)));
%       zmax=max(max(max(unum)));
%     else
%       zmin=min(min(unum));
%       zmax=max(max(unum));
%     end
%     if( zmin == zmax ) 
%       zmin = zmin -1;
%       zmax= zmax +1;
%     end
%     zmin=min(min(min(unum)));
%     zmax=max(max(max(unum)));
%     
%     if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
%       zmine=min(min(min(err)));
%       zmaxe=max(max(max(err)));
%     else
%       zmine=min(min(err));
%       zmaxe=max(max(err));
%     end
%     if( zmine == zmaxe )
%       zmine = zmin -1;
%       zmaxe= zmax +1;
%     end
%     zmine=min(min(min(err)));
%     zmaxe=max(max(max(err)));
% 
% figure(2)
% surf(y(1:end),x(1:end),uexact)
% view(0,90)
% shading interp;
%       set(gcf,'renderer','zbuffer');
%       set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
%       set(gca,'PlotBoxAspectRatio',[1 1 1])
%       mycolorbar('vert');
% 
% %figure(4)
% %surf(y(1:end),x(1:end),unum)
% %view(0,90)
% %shading interp;
% %      set(gcf,'renderer','zbuffer');
% %      set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
% %      set(gca,'PlotBoxAspectRatio',[1 1 1])
% %      mycolorbar('vert');
% 
% 
% 
% 
% figure(3)
% surf(y(1:end),x(1:end),err)
% view(0,90)
% shading interp;
%       set(gcf,'renderer','zbuffer');
%       set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmine,zmaxe]);
%       set(gca,'PlotBoxAspectRatio',[1 1 1])
%       mycolorbar('vert');
% 
% 
% %title(strcat(num2str(max(abs((uexact-u(:,fix(length(x)/2)))/max(abs(uexact))))),strcat('......',num2str(max(abs((uexact-u(:,fix(length(x)/2)))))))))
% end 


format long eng
errs(1)=max(err(:))/max(abs(uexact(:)));
%errs(3)=max(abs(err(:)./uexact(:)));
errs(2)=max(err(:));
errs
close all

end
