function showgrid_turb(do3d,clevs,jcs,watchit,saveit,spm,slicenum,filebase,iter)
file=strcat(filebase,'.');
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

nx=32;
Lx=1;
delx=Lx/nx;
xslice=min(max(slicenum,0),nx-1)*delx;

eps=0.0;
bounds=0;
az=0;
el=90;
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];

legmarksz = 8;

station_num=iter;
plot_component='Density_rho';
foundjmx=0;
jmxiter=1;

while foundjmx==0
    j_min=jmxiter;
    j_max=jmxiter;
    cd('..')
    [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
        = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0,spm);
    cd('mfiles')
    if isempty(xstm)
        jmx=jmxiter-1;
        foundjmx=1;
    else
        jmxiter=jmxiter+1;
    end
end

maxcol=0.8;
numcolorints=ceil((clevs)/6);
rgbarray=zeros(numcolorints*6+1,3);
rgbarray(1,:)=[0 0 0];
for i=1:numcolorints
    curval=(numcolorints-i+1)/numcolorints*maxcol;
    rgbarray((i-1)*6+2,:)=[curval 0 0];
    rgbarray((i-1)*6+3,:)=[0 curval 0];
    rgbarray((i-1)*6+4,:)=[0 0 curval];
    rgbarray((i-1)*6+5,:)=[0 curval curval];
    rgbarray((i-1)*6+6,:)=[curval 0 curval];
    rgbarray((i-1)*6+7,:)=[curval curval 0];
end

clevs=min(clevs,jmx-max(min(jcs),1)+1);

maxsz=4;
minsz=1;
if maxsz==minsz
    szs(1:clevs)=maxsz;
else
    if clevs>1
        szs=maxsz:(minsz-maxsz)/(clevs-1):minsz;
    else
        szs=maxsz;
    end
end
szs(:)=maxsz;

myjcs=zeros(clevs+1,1);
prv=0;
for i=1:clevs+1
    prcd=0;
    j=1;
    while prcd==0
        if length(jcs)<j
            jcs = [jcs prv+1];
        end
        if jcs(j)>prv
            myjcs(i)=jcs(j);
            rgbarray(i,:)=rgbarray(j,:);
            prv=jcs(j);
            prcd=1;
        else
            j=j+1;
        end
    end
end
legiter=1;

for curc=1:clevs
    j_min=max(max(myjcs(1:curc)),1);
    j_max=min(myjcs(curc+1)-1,jmx);
    if j_max == 0
        j_max = -1;
    end
    if j_max>=j_min
        if( dim*do3d == 3 )
            plot3(xmax+1,ymax+1,zmax+1,'o','Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
            minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
            xasp=(xmax-xmin)/minlen;
            yasp=(ymax-ymin)/minlen;
            zasp=(zmax-zmin)/minlen;
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
            set(gca,'FontSize',16)
            grid on
        else
            plot(xmax+1,ymax+1,'o','Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            minlen=min((xmax-xmin),(ymax-ymin));
            xasp=(xmax-xmin)/minlen;
            yasp=(ymax-ymin)/minlen;
            zasp=(zmax-zmin)/minlen;
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
            set(gca,'FontSize',16)
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        end
        if j_max==j_min
            tempstr=['level ' num2str(j_max)];
        else
            tempstr=['levels ' strcat(num2str(j_min),'-',num2str(j_max))];
        end
        forleg(1:length(tempstr),legiter)=tempstr;
        legiter=legiter+1;
        hold on
        view(az,el);
        legend(forleg','Location','BestOutside')
        set(gca,'FontSize',16)
    end
end

for curc=1:clevs
    j_min=max(max(myjcs(1:curc)),1);
    j_max=min(myjcs(curc+1)-1,jmx);
    if j_max == 0
        j_max = -1;
    end
    if j_max>=j_min
        cd('..')
        [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
            = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0,spm);
        cd('mfiles')
        
        Ly=ymax-ymin;
        ystm(ystm>Ly)=ystm(ystm>Ly)-Ly;
        
        fprintf('time = %12.8f\n', time);     % 6/7/07 addition
        
        if zmax == zmin
            zmin=zmax-1;
        end        
        if( dim*do3d == 3 )
            plot3(xstm,ystm,zstm,'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
            minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
            xasp=(xmax-xmin)/minlen;
            yasp=(ymax-ymin)/minlen;
            zasp=(zmax-zmin)/minlen;
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
            set(gca,'FontSize',16)
            grid on
        else
            if dim==2
                plot(xstm,ystm,'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            else
                mask=abs(zstm-xslice)<1.0e-10;
                plot(xstm(mask),ystm(mask),'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))                
            end
            minlen=min((xmax-xmin),(ymax-ymin));
            xasp=(xmax-xmin)/minlen;
            yasp=(ymax-ymin)/minlen;
            zasp=(zmax-zmin)/minlen;
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
            set(gca,'FontSize',16)
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        end
        set(gca,'FontSize',16)
        if watchit
            pause
        end
    end
end
hold off
curstr=strcat('plots/',filebase,'_grid_',num2str(iter),'.fig');
if saveit==1
    saveas(gcf,curstr)
end
