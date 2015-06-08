%___________________________________________________________________________________________
% PARAMETERS FOR BOTH SOLUTION AND GRID
    casefoldersup = 0; %number of folders to climb up to get to the root of the case
    ppfoldersup = 3;   %number of folder to climb up to get to the trunk of the code
        
    slicenum = 1;  %for 3d cases, slice number to plot... set 0 to sweep through all planes 
                                               %with pauses in between, and plot3d for grid
    dimtoslice = 1; %dimension to be sliced in for 3d cases with slicenum not equal to 0        

    colorbarloc = 'EastOutside';  %location of colorbar, set to 0 to not display colorbar
    legendloc   = 'EastOutside';  %location of legend, set to 0 to not display legend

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
        % PARAMETERS/home/wieland/Desktop/research/trunk/WorkCases/Scott
        %casefoldersup = 1; %number of folders to climb up to get to the root of the case
        %ppfoldersup = 4;   %number of folder to climb up to get to the trunk of the code
        %
        %slicenum = 1;  %for 3d cases, slice number to plot... set 0 to sweep through all planes with pauses in between
        %dimtoslice = 1; %dimension to be sliced in for 3d cases with slicenum not equal to 0
        %
        docont=0; %set 1 to use contourf, set 0 to use surf
        %
        %colorbarloc = 'EastOutside';  %location of colorbar, set to 0 to not display colorbar
        %___________________________________________________________________________________________
        
        saveit = 0;
        spm = 'p';
        myplot_comp_u = 'X_Velocity';
        myplot_comp_v = 'Y_Velocity';
        filebase = 'trevor_2';
        stat_final = 298;
        stat_start = 0;
        timesteps = stat_final - stat_start + 1; 
       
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
        
        station_num = stat_start;
        
        for i = 1:timesteps
            
        [u(:,:,i),x(:,i),y(:,i),z(:,i),nx(i),ny(i),nz(i),dim,time(i)] = inter3d(file,eps,bounds,myplot_comp_u,j_range,station_num,spm);
        [v(:,:,i),xv(:,i),yv(:,i),zv(:,i),nxv(i),nyv(i),nzv(i),dim,timev(i)] = inter3d(file,eps,bounds,myplot_comp_v,j_range,station_num,spm);
        
        station_num = station_num + 1;
        end
        

        cd(local_dir)
        

        


