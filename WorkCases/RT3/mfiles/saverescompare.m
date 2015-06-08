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
        myplot_comp_Y = 'Mass_Frac_1';
        filebase1 = 'trevor_1';
        filebase2 = 'trevor_2'
        stat_final = 143;
        stat_start = 0;
        timesteps = stat_final - stat_start + 1; 
       
        file1=strcat(filebase1,'.');
        file2=strcat(filebase2,'.');
        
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
        
        station_num = stat_final;
       
            
        [ui,x,y,z,nx,ny,nz,dim,time] = inter3d(file1,eps,bounds,myplot_comp_u,j_range,station_num,spm);
        [vi,x,y,z,nx,ny,nz,dim,time] = inter3d(file1,eps,bounds,myplot_comp_v,j_range,station_num,spm);
        [Yi,x,y,z,nx,ny,nz,dim,time] = inter3d(file1,eps,bounds,myplot_comp_Y,j_range,station_num,spm);
        
        [uc,x,y,z,nx,ny,nz,dim,time] = inter3d(file2,eps,bounds,myplot_comp_u,j_range,station_num,spm);
        [vc,x,y,z,nx,ny,nz,dim,time] = inter3d(file2,eps,bounds,myplot_comp_v,j_range,station_num,spm);
        [Yc,x,y,z,nx,ny,nz,dim,time] = inter3d(file2,eps,bounds,myplot_comp_Y,j_range,station_num,spm);
        

        figure(1)
        hold all
        subplot(1,6,1)
        caxis([0 1])
        surface(y,x,Yi','EdgeColor','none')
        title('Incompressible Mass Fraction')
        subplot(1,6,4)
        caxis([0 1])
        surface(y,x,Yc','EdgeColor','none')
        title('Compressible Mass Fraction')
        
        minu = min(min(min(ui)),min(min(uc)));
        minu = min(minu,min(min(vi)));
        minu = min(minu,min(min(vc)));
        maxu = max(max(max(ui)),max(max(uc)));
        maxu = max(maxu,max(max(vi)));
        maxu = max(maxu,max(max(vc)));
        
        
        figure(1)
        hold all
        subplot(1,6,2)
        caxis([minu maxu])
        surface(y,x,ui','EdgeColor','none')
        title('Incompressible U Velocity')
        subplot(1,6,3)
        caxis([minu maxu])
        surface(y,x,vi','EdgeColor','none')
        title('Incompressible V Velocity')
        subplot(1,6,5)
        caxis([minu maxu])
        surface(y,x,uc','EdgeColor','none')
        title('Compressible U Velocity')
        subplot(1,6,6)
        caxis([minu maxu])
        surface(y,x,vc','EdgeColor','none')
        title('Compressible V Velocity')
        
        
        

        cd(local_dir)
        

        


