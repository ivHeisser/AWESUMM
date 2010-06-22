function showpardom(spm,filebase,iter)

close all
file=strcat(filebase,'.')
%watchit='true';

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

maxrat=10;

eps=-1.0;
j_range=[0 20];
bounds=[-3 3 0 1 0 100];
x0=[0 0 0 2];
n0=[[0 0 -1]' [0 0 1]'];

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

plot_component='MyDomain';



%j_max=3;
    cd('..')
    [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
        = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,0,x0,n0,spm);
    cd('mfiles')

    size(xstm)
    size(ystm)
    size(zstm)
    
    max(zstm)
    min(zstm)

    nps=max(zstm)+1
    
    scatter(xstm,ystm,2,zstm)
    colorbar('SouthOutside')
    colormap(jet(nps))
    set(gca,'clim',[-0.5 nps-0.5])

                minlen=min((xmax-xmin),(ymax-ymin));
            yasp=min((ymax-ymin)/minlen,maxrat);
            xasp=min((xmax-xmin)/minlen,maxrat);
            
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,1])
            set(gca,'FontSize',20)
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
            
            axis off
    
%     size(zstm)
%     pause
%     cd('..')
% 
%     [u_var,x,y,z,nx,ny,nz,dim,time] ...
%         =  inter3d(file,eps,bounds,'MyDomain',[j_min,j_max],station_num,spm);
%     cd('mfiles')
%     
% minx=min(x);
% miny=min(y);
% dx=x(2)-x(1);
% dy=y(2)-y(1);
% 
% size(u_var)
% 
% usex=(xstm-minx)/dx+1;
% usey=(ystm-miny)/dy+1;
% 
% nu=length(usex);
% 
% uuse=zeros(1,nu);
% for i=1:nu
%     uuse(i)=u_var(usey(i),usex(i));
% end
% uuse

%i=1
%for i=0:31

%plot(ystm(uuse>(i-0.5) && uuse<(i+0.5)),xstm(uuse>(i-0.5) && uuse<(i+0.5)),'o','Markersize',2,'MarkerEdgeColor','b','MarkerFaceColor','b')
%plot([ystm ystm+(ymax+ymin)/2],[xstm xstm],'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))




