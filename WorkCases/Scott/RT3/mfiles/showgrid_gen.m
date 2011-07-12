function showgrid_gen(jcs,j_mx_grid,watchit,saveit,spm,filebase,iter)
%plot grid in variable colors
%written by Scot Reckinger
%___________________________________________________________________________________________
%INPUTS
% jcs       - list of minimum levels for plotting in ascending order... put zero in places where you want to skip a color
% j_mx_grid - maximum level for plotting grid (basically a bound on the highest color level)
% watchit   - set 1 to pause at all color levels so that the levels can be "watched"... set 0 to do all color levels (no pausing)
% saveit    - set 1 to save .fig... set 0 to not save figure
% spm       - 's' for serial... 'p' for parallel
% filebase  - file_gen from .inp file... without the '.' at the end... I add it automatically
% iter      - station_num (# of the .res file)
%___________________________________________________________________________________________
% PARAMETERS 

maxsz=4;  %maximum marker size... I like 4
minsz=1;  %minimum marker size... I like 1
dotorcircle='o'; %  'o' or '.'... or whatever marker you want to plot 
maxcol=0.8;  %  maximum scale for colors... 1 is max... I like 0.8

legmarksz = 8;  %marker size for legend... I like 8... 0 if you do not want a legend
legdotorcircle='o'; %marker for legend... best to use 'o' 

casefoldersup = 1; %number of folders to climb up to get to the root of the case
ppfoldersup = 4;   %number of folder to climb up to get to the trunk of the code   

slicenum = 1;  %for 3d cases, slice number to plot... set 0 to use plot3d
dimtoslice = 3; %dimension to be sliced in for 3d cases with slicenum not equal to 0

%___________________________________________________________________________________________

file=strcat(filebase,'.');

local_dir = pwd;
if isunix
    pl = '/';
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = pwd;
for i=1:ppfoldersup
    POSTPROCESS_DIR = [POSTPROCESS_DIR pl '..' ];
end
POSTPROCESS_DIR = [POSTPROCESS_DIR pl 'post_process'];
path(path,POSTPROCESS_DIR)

eps=0.0;
bounds=0;
az=0;
el=90;
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];

station_num=iter;

plot_component='Density_rho';
foundjmx=0;
jmxiter=1;

delx=1.0e10;
while foundjmx==0
    j_min=jmxiter;
    j_max=jmxiter;
    for i=1:casefoldersup
        cd('..')
    end
    [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
        = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0,spm);
    if slicenum>0 && dim==3
        if dimtoslice==1
            stmsrt=sort(xstm);
        elseif dimtoslice==2
            stmsrt=sort(ystm);
        else
            stmsrt=sort(zstm);
        end
        xdiff=abs(stmsrt(2:end)-stmsrt(1:end-1));
        if sum(xdiff>0)>0
            mydel=min(xdiff(xdiff>0));
            delx=min(delx,mydel);
        end
    end
    cd(local_dir)
    if isempty(xstm)
        jmx=jmxiter-1;
        foundjmx=1;
    else
        jmxiter=jmxiter+1;
    end
end

if slicenum>0 && dim==3
    if dimtoslice==1
        xslice=max(min(xmin+(slicenum-1)*delx,xmax),xmin);
    elseif dimtoslice==2
        xslice=max(min(ymin+(slicenum-1)*delx,ymax),ymin);   
    else
        xslice=max(min(zmin+(slicenum-1)*delx,zmax),zmin);           
    end
end

jcs(jcs>j_mx_grid) = 0;
jcs(jcs>jmx) = 0;
jcs(jcs<0) = 0;

numcolors = length(jcs);

curlev=0;
for i=1:numcolors
    if jcs(i)<=curlev
        jcs(i)=0;
    else
        curlev=jcs(i);
    end
end

myjcs=jcs(jcs>0);
myjcs=[myjcs min(jmx,j_mx_grid)+1];
clevs=sum(jcs>0);

numcolorints=ceil((numcolors)/6);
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

curc=1;
for i=1:numcolors
    if jcs(i)>0
        rgbarray(curc,:)=rgbarray(i,:);
        curc=curc+1;
    end
end

if clevs==1
    szs(1)=maxsz;
else
    if maxsz==minsz
        szs(1:clevs)=maxsz;
    else
        szs=maxsz:(minsz-maxsz)/(clevs-1):minsz;
    end
end

legiter=1;

for curc=1:clevs
    j_min=myjcs(curc);
    j_max=myjcs(curc+1)-1;
    if j_max == 0
        j_max = -1;
    end
    if j_max>=j_min
        if zmax == zmin
            zmin=zmax-1;
        end
        if dim == 3 && slicenum==0
            plot3(xmax+1,ymax+1,zmax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
        else
            if dim==3 && dimtoslice==1
                plot(ymax+1,zmax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            elseif dim==3 && dimtoslice==2
                plot(xmax+1,zmax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            else
                plot(xmax+1,ymax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            end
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
    j_min=myjcs(curc);
    j_max=myjcs(curc+1)-1;
    if j_max == 0
        j_max = -1;
    end
    if j_max>=j_min
        for i=1:casefoldersup
            cd('..')
        end
        [xstm,ystm,zstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time] ...
            = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,1,x0,n0,spm);
        cd(local_dir)
            
        if zmax == zmin
            zmin=zmax-1;
        end
        
        minlen=min((xmax-xmin),(ymax-ymin));
        yasp=(ymax-ymin)/minlen;
        xasp=(xmax-xmin)/minlen;
        zasp=(zmax-zmin)/minlen;
        
        if dim == 3 && slicenum==0
            plot3(xstm,ystm,zstm,dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
            set(gca,'xlim',[ymin,ymax],'ylim',[xmin,xmax],'zlim',[zmin,zmax]);
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
            set(gca,'FontSize',16)
            grid on
        else
            if dim==2
                plot(xstm,ystm,dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
                set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
                set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
            else
                if dimtoslice==1
                    mask=abs(xstm-xslice)<1.0e-10;
                    plot(ystm(mask),zstm(mask),dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
                    set(gca,'PlotBoxAspectRatio',[yasp,zasp,xasp])
                    set(gca,'xlim',[ymin,ymax],'ylim',[zmin,zmax]);
                elseif dimtoslice==2
                    mask=abs(ystm-xslice)<1.0e-10;
                    plot(xstm(mask),zstm(mask),dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
                    set(gca,'PlotBoxAspectRatio',[xasp,zasp,yasp])
                    set(gca,'xlim',[xmin,xmax],'ylim',[zmin,zmax]);
                else
                    mask=abs(zstm-xslice)<1.0e-10;
                    plot(xstm(mask),ystm(mask),dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
                    set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
                    set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
                end
            end
            set(gca,'FontSize',16)
        end
        hold on
        view(az,el);
        if slicenum==0 && dim==3
            view(30,30);
        end
        set(gca,'FontSize',16)
        if watchit
            pause
        end
    end
end
hold off
curstr=strcat('plots/',filebase,'_grid_',num2str(iter),'.fig');
if saveit
    saveas(gcf,curstr)
end


