function showgrid(doleg,xoffset,yshift,maxrat,clevs,jcs,watchit,saveit,spm,usehighiter,filebase,iter)

%close all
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
    if length(xstm)==0
        jmx=jmxiter-1
        foundjmx=1
    else
        jmxiter=jmxiter+1
    end
end

maxcol=0.8
numcolorints=ceil((clevs-1)/6)
rgbarray=zeros(numcolorints*6+1,3)
rgbarray(1,:)=[0 0 0]
for i=1:numcolorints
    curval=(numcolorints-i+1)/numcolorints*maxcol
    rgbarray((i-1)*6+2,:)=[curval 0 0]
    rgbarray((i-1)*6+3,:)=[0 curval 0]
    rgbarray((i-1)*6+4,:)=[0 0 curval]
    rgbarray((i-1)*6+5,:)=[0 curval curval]
    rgbarray((i-1)*6+6,:)=[curval 0 curval]
    rgbarray((i-1)*6+7,:)=[curval curval 0]
end

clevs=min(clevs,jmx-max(min(jcs),1)+1)+1;

maxsz=4;
minsz=1;
if maxsz==minsz
    szs(1:clevs)=maxsz;
else
    szs=maxsz:(minsz-maxsz)/(clevs-1):minsz
end

myjcs=zeros(clevs+1,1);
prv=0;
for i=1:clevs+1
    prcd=0;
    j=1;
    while prcd==0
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
%myjcs(1:length(jcs))=jcs;
legiter=1;

for curc=1:clevs
    j_min=max(max(myjcs(1:curc)),1)
    j_max=min(myjcs(curc+1)-1,jmx)
    if j_max == 0
        j_max = -1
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
        
        xbeg=max(fix(xoffset/(xmax-xmin)*length(xstm)),1);
        xend=length(xstm)-fix(xoffset/(xmax-xmin)*length(xstm));
        xmin=xmin+xoffset;
        xmax=xmax-xoffset;
        if zmax == zmin
            zmin=zmax-1;
        end
        ymax=2*ymax-ymin
        
        plotdim = 3;
        if( dim == 3 )
            %plot3(xstm,ystm,zstm,'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(clevs+1-curc,:),'MarkerFaceColor',rgbarray(clevs+1-curc,:))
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
            %plot(ystm,xstm,'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(clevs+1-curc,:),'MarkerFaceColor',rgbarray(clevs+1-curc,:))
            plot([ystm ystm+(ymax+ymin)/2],[xstm xstm],'o','Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            minlen=min((xmax-xmin),(ymax-ymin));
            yasp=min((ymax-ymin)/minlen,maxrat);
            xasp=min((xmax-xmin)/minlen,maxrat);
            zasp=min((zmax-zmin)/minlen,maxrat);
yasp
xasp
zasp
            set(gca,'PlotBoxAspectRatio',[yasp,xasp,zasp])
            set(gca,'FontSize',16)
            set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax]);
        end
        %tempstr=strcat('j=',num2str(j_min),' to j=',num2str(j_max))
        if j_max==j_min
            tempstr=['level ' num2str(j_max)]
        else
            tempstr=['levels ' strcat(num2str(j_min),'-',num2str(j_max))]
        end
        forleg(1:length(tempstr),legiter)=tempstr;
        legiter=legiter+1;
        hold on
        view(az,el);
        %if (doleg==1) 
            legend(forleg','Location','BestOutside')
        %end
        %set(mya(1),'Markersize',10); % This line changes the legend marker size 
        set(gca,'FontSize',16)
 %       title(['Grid at time ', num2str(time,'%8.3f')],'FontSize',18)
 %       title('Grid','FontSize',18)
        if watchit
            pause
        end
    end
end
hold off
if (doleg==1) 
    l=findobj(gcf,'tag','legend') ;
    mya=get(l,'children');
    set(mya(1:3:end),'Markersize',8); % This line changes the legend marker size 
end

curstr=strcat('plots/',filebase,'_grid_',num2str(iter),'.fig');
if saveit==1
    saveas(gcf,curstr)
end
%curstr=strcat('plots/',filebase,'_grid_',num2str(iter),'.eps');
%if saveit==1
%    saveas(gcf,curstr)
%end
%close all

