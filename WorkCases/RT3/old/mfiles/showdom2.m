function showdom2(xoffset,yshift,maxrat,clevs,jcs,watchit,saveit,spm,filebase,iter)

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

legmarksz = 8;

eps=0.0;
bounds=0;
az=0;
el=90;
x0=[0 0 0 clevs];
n0=[[0 0 1]' [0 0 -1]'];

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
    szs=maxsz:(minsz-maxsz)/(clevs-1):minsz;
end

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
        if zmax == zmin
            zmin=zmax-1;
        end
        if( dim == 3 )
            plot3(xmax+1,ymax+1,zmax+1,'o','Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
            minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
            xasp=min((xmax-xmin)/minlen,maxrat);
            yasp=min((ymax-ymin)/minlen,maxrat);
            zasp=min((zmax-zmin)/minlen,maxrat);
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
            set(gca,'FontSize',16)
            grid on
        else
            plot(ymax+1,xmax+1,'o','Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            minlen=min((xmax-xmin),(ymax-ymin));
            xasp=min((xmax-xmin)/minlen,maxrat);
            yasp=min((ymax-ymin)/minlen,maxrat);
            zasp=min((zmax-zmin)/minlen,maxrat);
            set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp]);
            set(gca,'FontSize',16)
            set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax]);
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
        ystm=ystm+yshift;
        ystm(ystm>Ly)=ystm(ystm>Ly)-Ly;
        
        fprintf('time = %12.8f\n', time);     % 6/7/07 addition
        
        xmin=xmin+xoffset;
        xmax=xmax-xoffset;
        if zmax == zmin
            zmin=zmax-1;
        end
        ymax=2*ymax-ymin;
        
        if( dim == 3 )
 
            plot3(xstm,ystm,zstm,'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))

            set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
            minlen=min(min((xmax-xmin),(ymax-ymin)),(zmax-zmin));
            yasp=min((ymax-ymin)/minlen,maxrat);
            xasp=min((xmax-xmin)/minlen,maxrat);
            zasp=min((zmax-zmin)/minlen,maxrat);
            set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
            set(gca,'FontSize',16)
            grid on
        else
            for pc=1:clevs
            plot([ystm(zstm==pc-1) ystm(zstm==pc-1)+(ymax+ymin)/2],[xstm(zstm==pc-1) xstm(zstm==pc-1)],'o','Markersize',szs(pc),'MarkerEdgeColor',rgbarray(pc,:),'MarkerFaceColor',rgbarray(pc,:))
            end
            minlen=min((xmax-xmin),(ymax-ymin));
            yasp=min((ymax-ymin)/minlen,maxrat);
            xasp=min((xmax-xmin)/minlen,maxrat);
            zasp=min((zmax-zmin)/minlen,maxrat);
            set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
            set(gca,'FontSize',16)
            set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax]);
        end
        hold on
        view(az,el);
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


