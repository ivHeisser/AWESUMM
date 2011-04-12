function showme_vecplot(file, iter, procnum)
close all
%close all hidden

%Info on types of plots, 
  cntnum=100;   %sets number of contours
  vectoryn=1;   %1-yes, otherwise no, used to plot vectors over first velocity plot
  space=1000;      %used to space out vectors
  fileformat = '.fig';
  setsurfscale = 1;   %0-want to set scale for surface/line plots, 1-default
  surfscale = 10e-4;   %set scale for surface/line plots
  %savefile = 0;  %1-if want figure saved to file, 0-don't save to file
  dt_write = 0.01;   %used for plotting analytic solution
  analyticsoln=0;      %1-want to plot analytic solution of eta
  colorabaropt = 1;     %if 1, colorbar is on
  j_max_vector = 5;      %j_max for velocity vector plot
  colorforgrid='k';
  mrkszforgrid=1;
  j_min_forgrid=3;
  j_max_forgrid=10;

 slice=80;           %slice for using line plot above
 

%To get path

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl 'post_process']

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)

%Parameters for inter3d
global mrkcl mrksz
mrkcl = [0,0,0];
mrksz = 1;
eps=0.0;
bounds=[0];
j_range= [0 12];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum=procnum;
%close all



figure

%subplot(1, 2, 1)
%   [mask,x,y,z,nx,ny,nz,dim,time] ...
%       =  inter3d(file,eps,bounds,'Mask',j_range,station_num, procnum);

  [u,x_v,y_v,z_v,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Ux',[0, j_max_vector],station_num, procnum);

  [v,x_v,y_v,z_v,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,'Uy',[0, j_max_vector],station_num, procnum);
  
   [eta,x_v,y_v,z_v,nx,ny,nz,dim,time] ...
       =  inter3d(file,eps,bounds,'eta',[0, j_max_vector],station_num, procnum);
   
      [mask,x_v,y_v,z_v,nx,ny,nz,dim,time] ...
       =  inter3d(file,eps,bounds,'Mask',[0, j_max_vector],station_num, procnum);
   
[X,Y]=meshgrid(x_v, y_v);
  
contourf(x_v, y_v, eta, 1000)
%caxis([-1e-6, 1e-6])
colormap cool
%vor_pal
axis equal
axis tight
axis off
%filename=['sw_tsunami_movie/sw_na.', num2str(iter, '%04.0f'), '.fig']
%saveas(gcf, filename)

  space=5;
  scale=1;

%   for j=1:length(y_v)
%       mask_new(1+length(y_v)-j, :) = 1-mask(j, :);
%   end
%   
%  for j=1:length(y_v)
%       eta_new(1+length(y_v)-j, :) = eta(j, :);
%  end
%   
% 
% % h=imagesc(x_v, y_v, mask_new)
% % colormap gray 
% % rgbImage = imcapture(h, 'img', 0);
% % clf;
% % imagesc(x_v, y_v, rgbImage);
% 
% 
% % Create the background
% % This example uses a blend of colors from left to right, converted to a TrueColor image
% % Use repmat to replicate the pattern in the matrix
% % Use the "jet" colormap to specify the color space
% %bg = ind2rgb(repmat(1:64,64,1),jet(64));
% h1=imagesc(x_v, y_v, eta_new);
% caxis([-3e-6, 3e-6])
% colormap jet 
% bg = imcapture(h1, 'img', 0);
% 
% 
% % Create an image and its corresponding transparency data
% % This example uses a random set of pixels to create a TrueColor image
% %im = rand(100,100,3);
% %bg = ind2rgb(repmat(1:64,64,1),jet(64));
% % h2=imagesc(x_v, y_v, mask_new);
% % colormap gray 
% % bg = imcapture(h2, 'img', 0);
% rgb = imread('pac_mask_new.png');
% im = rgb(1:16:end, 1:16:end, 1);
% imshow(im)
% pause
% 
% % Make the image fade in from left to right by designing its alphadata
% % Use repmat to replicate the pattern in the transparency fading
% %imAlphaData = repmat(0:1/size(im,2):1-1/size(im,2),size(im,1),1);
% imAlphaData = repmat(0:1/size(im,2):1-1/size(im,2), size(im,1),1);
% 
% % Display the images created in subplots
% % hf = figure('units','normalized','position',[.2 .2 .6 .6]);
% % ax1 = subplot(2,3,1);
% % ibg = image(bg);
% % axis off
% % title('Background')
% % ax2 = subplot(2,3,4);
% % iim = image(im);
% % axis off
% % title('Image without transparency yet')
% 
% % Now set up axes that overlay the background with the image
% % Notice how the image is resized from specifying the spatial
% % coordinates to locate it in the axes.
% % ax3 = subplot(2,3,[2:3, 5:6]);
% ibg2 = image(bg);
% axis off
% hold on
% % Overlay the image, and set the transparency previously calculated
% iim2 = image(im);
% colormap gray
% alpha(.75)
% %set(iim2,'FaceAlpha','color');
% %title(sprintf('Using transparency while overlaying images:\nresult is multiple image objects.'))
% 
% % rgb = imread('pac_mask_new.tif');
% % rgb_less = rgb(1:16:end, 1:16:end);
% % h = imshow(rgb_less);
% % hold on
% % contourf(eta_new)
% % vor_pal
% % alpha(.2)
% 
% % imagesc(maskimage)
% % colormap gray
% % axis image
% % axis off
% 
%   
%   
% % colormap([jet(64); gray(64)])
% %  h(1) = surf(x_v, y_v, (1-mask))
% %  alpha(.5)
% %  hold on 
% %  h(2) = surf(x_v, y_v, eta)
% %  %alpha(.1)
% %  hold off
% %  
% %  set(h(2), 'ZData', -10+0*eta)
% %  set(h(1), 'FaceColor', 'interp', 'EdgeColor', 'interp')
% %  set(h(2), 'FaceColor', 'interp', 'EdgeColor', 'interp')
% %  view(2)
% % 
% %  
% %  m=64;
% %  cmin = min(eta(:));
% %  cmax = max(eta(:));
% %  
% %  C1 = min(m, round((m-1)*(eta-cmin)/(cmax-cmin))+1);
% %  C2 = 64+C1;
% %  
% %  set(h(1), 'CData', C1);
% %  set(h(2), 'CData', C2);
% %  
% %  caxis([min(C1(:)) max(C2(:))])
%  
%  
% %   vel_mag=sqrt(u.^2+v.^2);
% %   mycontourf(x_v, y_v, eta)
% %   colormap jet
% %   hold on
% %   contour(x_v, y_v, (1-mask))
% %   alpha(0.5)
% %   colormap gray
% %   %colormap cool
% %   %axis([-0.1 1.6 -0.1 1.1])
% %   axis equal
% %   %axis([-0.1 1.1 -0.1 1.1])
% %   %caxis([min(min(eta)) 1])
% %   %axis equal
% %   axis tight
% %  % title('Velocity Vectors with Sea Surface Height Contours', 'fontsize', 14)
% %  % xlabel('x', 'fontsize', 14)
% %  % ylabel('y', 'fontsize', 14)
% %    set(gca,'XTick',0)
% %    set(gca,'XTickLabel',{})
%    set(gca,'YTick',0)
%    set(gca,'YTickLabel',{})
%
% figure
%  quiver(x_v(1:space:end)', y_v(1:space:end)', u(1:space:end,1:space:end), v(1:space:end,1:space:end), scale, 'k', 'Linewidth', 1, 'MaxHeadSize', 1)
%   
%   axis equal
%   axis tight

  %subplot(1, 2, 2)

  
%[xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
%    = res2matlab(file,eps,bounds,'Ux',j_min_forgrid,j_max_forgrid,station_num,1,x0,n0, procnum);
 
%plot(xstm,ystm,'o','MarkerEdgeColor',colorforgrid,'MarkerFaceColor',colorforgrid,'Markersize',mrkszforgrid);
%axis equal
%set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
 
%title('Adaptive Grid', 'fontsize', 14)
%xlabel('x', 'fontsize', 14)
%ylabel('y', 'fontsize', 14)

%subplot('Position',[0.1, 0.05, 0.8, 0.02])
%subplot(2, 2, 3:4)
%barh(time, 'm')
%set(gca,'XLim',[0 .02231])
%set(gca,'YLim',[0.6 1.4]) 
%set(gca,'YTick',[])
%set(gca,'XTick',[0 43.4])
%set(gca,'XTickLabel','0 | end')
%title('Time','fontsize', 14)



%axis equal
%axis tight
%axis([0 1 0 43.4])
%axis tight
%  
savefile=0;
  if savefile==1
    fileformat='eps'
    name=['ImageFiles/FoxKemperComparisonFigs/', file, fileformat]
    saveas(gcf, name, fileformat)
    %print(gcf, '-dill', file)
  end
% 
%   
  
 
