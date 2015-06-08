function showsol_gen(saveit,spm,myplot_comp,filebase,station_num)
%plot solution in variable colors
%written by Scot Reckinger
%___________________________________________________________________________________________
%INPUTS
% saveit      - set 1 to save .fig... set 0 to not save figure
% spm         - 's' for serial... 'p' for parallel
% myplot_comp - variable name of component to be plotted
% filebase    - file_gen from .inp file... without the '.' at the end... I add it automatically
% station_num - station number (# of the .res file)
%___________________________________________________________________________________________
% PARAMETERS

casefoldersup = 1; %number of folders to climb up to get to the root of the case
ppfoldersup = 4;   %number of folder to climb up to get to the trunk of the code

slicenum = 1;  %for 3d cases, slice number to plot... set 0 to sweep through all planes with pauses in between
dimtoslice = 1; %dimension to be sliced in for 3d cases with slicenum not equal to 0

docont=2; %set 1 to use mycontourf, set 0 to use surf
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
j_range=[0 20];
bounds=[0];
az=0;
el=90;

for i=1:casefoldersup
    cd('..')
end
[u_var,x,y,z,nx,ny,nz,dim,time] = inter3d(file,eps,bounds,myplot_comp,j_range,station_num,spm);
cd(local_dir)

fprintf('time = %12.8f\n', time);     % 6/7/07 addition

if( dim==3 )
    cmin=min(min(min(u_var)));
    cmax=max(max(max(u_var)));
else
    cmin=min(min(u_var));
    cmax=max(max(u_var));
end
if( cmin == cmax )
    cmin = cmin -1;
    cmax = cmax +1;
end

if dimtoslice==1
    nd=nx;
    dirstr='x';
elseif dimtoslice==2
    nd=ny;
    dirstr='y';
else
    nd=nz;
    dirstr='z';
end

sweeps=nd*2;
if dim==2 || slicenum>0
    sweeps=1;
end
for myzslice = 1:sweeps
    zslice=mod(myzslice-1,nd-1)+1;
    if slicenum>0
        zslice=min(max(slicenum,1),nd);
    end
    set(cla,'nextplot','replace')
    if dim==2
        u_var_plot(:,:)=u_var(:,:);
        x_plot=x;
        y_plot=y;
    else
        if dimtoslice==1
            u_var_plot(:,:)=u_var(zslice,:,:);
            x_plot=y;
            y_plot=z;
        elseif dimtoslice==2
            u_var_plot(:,:)=u_var(:,zslice,:);
            x_plot=x;
            y_plot=z;
        else
            u_var_plot(:,:)=u_var(:,:,zslice);
            x_plot=x;
            y_plot=y;
        end
    end
    if docont==1
        mycontourf(x_plot,y_plot,u_var_plot);
    else
        surface(x_plot,y_plot,u_var_plot);
        shading interp;
    end
    view(az,el);
    if cmin==cmax
        cmin=cmax-1;
    end
    caxis([cmin cmax]);
    set(gcf,'renderer','zbuffer');
    xmin=min(x_plot);
    xmax=max(x_plot);
    ymin=min(y_plot);
    ymax=max(y_plot);
    set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
    minlen=min((xmax-xmin),(ymax-ymin));
    yasp=(ymax-ymin)/minlen;
    xasp=(xmax-xmin)/minlen;
    zasp=(cmax-cmin)/minlen;
    set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp]);
    colorbar;
    set(gca,'clim',[cmin,cmax]);
    set(gca,'FontSize',16)
    if( sweeps ~= 1 )
        display(['Sweeping through domain - on ',dirstr,'-plane ', num2str(myzslice), ' of ', num2str(nd) ' - Hit ENTER to continue'])
        pause;
    end
end
curstr=strcat('plots/',filebase,'_',myplot_comp,'_',num2str(station_num),'.fig');
if saveit==1
    saveas(gcf,curstr)
end

