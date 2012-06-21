function showall(el_cleanup,el_spm,el_twodiff,el_myplot,el_filebase,el_station_num,xmin,xmax)
%plot solution and/or grid
%written by Scot Reckinger
%___________________________________________________________________________________________
%INPUTS
% el_spm          - 's' for serial... 'p' for parallel
% el_myplot       - name used in varlist function to set the components to be plotted; varlist will list all vars in this form {'var1', 'var2', 'var3'}
% el_filebase     - file_gen from .inp file... without the '.' at the end... I add it automatically
% el_station_num  - station number (# of the .res file)
%___________________________________________________________________________________________
% PARAMETERS FOR BOTH SOLUTION AND GRID

    el_jcs  = 0:20;   % jcs       - list of minimum levels for plotting in ascending order... put zero in places where you want to skip a color
    el_foundjmx = 0;
    el_xslice = 0.0;
    el_watchit = 0; % watchit   - set 1 to pause at all color levels so that the levels can be "watched"... set 0 to do all color levels (no pausing)
    el_saveit  = 0;  % saveit    - set 1 to save .fig... set 0 to not save figure   
    savestr = 'YVG';  %savestr: label to add to the filenames for saving

    casefoldersup = 1; %number of folders to climb up to get to the root of the case
    ppfoldersup = 4;   %number of folder to climb up to get to the trunk of the code
        
    slicenum = 1;  %for 3d cases, slice number to plot
    dimtoslice = 3; %dimension to be sliced in for 3d cases with slicenum not equal to 0        
    slideshow = 0;  %flip through domain if equal to 1 for 3d case... first var only
    slidenums = 16;  %number of slides during slidshow, 0 to show all
    waitforme = 0;  %set to length of pause during slideshow, otherwise set to zero to flip through manually
    
    colorbarloc    = 'SouthOutside';  %location of colorbar, set to 0 to not display colorbar
    legendloc      = 'EastOutside';  %location of legend, set to 0 to not display legend
    domlegendloc   = 'EastOutside';  %location of legend for domain, set to 0 to not display legend
    docont = 0; %set 1 to use contourf, set 2 to use mycontourf, set 0 to use surf
    
    posfrac = [0.9 0.85];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1
    axesshift = [-0.05 0.0 0.02 0.0];  %relative shift applied to axes if centerting is needed... [left bottom width height]... normalized units, so width=1 uses the entire figure
    
    bounds = [xmin xmax 0 1 0 1];
    j_maxes = 4; %j_mx for scalar and vector zeros are reset to 20 
    coefjs = [4 4];%
    
    scalarnum = 1; %variable number in el_myplot_comps of scalar to be plotted, set to 0 to call user_scalarmod, set <0 to not plot a scalar
    vectornum = -[2,3]; %variable numbers in el_myplot_comps of vectors to be plotted, set to [0, 0] to call user_vectormod, set either number <0 to not plot a vector     
    numxlines  = -9; %number of x-lines to plot        
    numylines  = -9; %number of y-lines to plot        
    
    xjmp = 32;  %step in x for plotting arrows in vector plot, set to 0 to use xpts
    yjmp = 32;  %step in y for plotting arrows in vector plot, set to 0 to use ypts    
    xpts = 0;  %number of arrows in x-direction for vector plot, set to 0 to plot every point
    ypts = 0;  %number of arrows in y-direction for vector plot, set to 0 to plot every point
    
    rotateit = 0; %flip x and y using view
    flipxy = 1; %flip x and y 
    loopx = 1; %loop x coord - after flipxy   
    loopy = 0; %loop y coord - after flipxy
    
    stackhorz = 1; %1 to stack plots horizontally, 0 to stack vertically
    docoef = 0;    %1 to do coef, 2 to do coef only
    dogrid = 1;    %1 to do grid
    dodom = 1;     %1 to do domain
    dovec = 0;     %which subplot to put vector on, set =0 to give vector its own subplot
    dostat = 0;    %1 to call user_statread function to plot stat
    forceno2Dplots = 0;
    
    plotdom = 1;   %1 to use plot for domain... 0 to use scatter, which can be more expensive, but faster
    doasp = 1 ;    %1 to set true Aspect Ratio
    
    gridvar = 1;   %number in list to use for grid, coef, domain, etc.
    
    varmaxes = -0.1;%[0.6 1.5 2.5];
    varmines = 0.1;%[0.4 0.5 -2.5];
    vartitles ={};% {'Mass Fraction', 'Vorticity','Grid'};
%_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _     

    At=0.9;%51020408;
    delp=0.01;
    gamma=1.4;

%_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _     

    At=At/(1-2*delp);

    el_station_num2=-1;
    if el_twodiff==1
        el_station_num2=el_station_num(2);
        el_station_num =el_station_num(1); 
        el_filebase2=char(el_filebase(2));
        el_filebase =char(el_filebase(1));
    end

    el_j_mx = max(el_jcs);    % j_mx_grid - maximum level for plotting grid (basically a bound on the highest color level)
    el_xslice = 0.0;
    el_xmax = 1;
    el_ymax = 1;
    el_xmin = 0;
    el_ymin = 0;    
    
    np=1;
    if dogrid==1
        domlegendloc=0;
    end

    if el_cleanup==1
        close all
    end
    cmax=1;
    numplots=0;
    
    scrsz = get(0,'ScreenSize');
    if length(axesshift)~=4
        axesshift=[0 0 0 0];
    end
    if length(posfrac)==2
        for ii=1:2
            posfrac(ii)=max(min(posfrac(ii),1),0);
        end
    else
        posfrac=[0.5 0.5];
    end
    
    [el_myplot_comps] = varlist(el_myplot);
    
    if slideshow==1
        [xs3D, ys3D, zs3D, u_vars3D] = user_readallvars3D(el_myplot_comps, el_filebase, el_station_num, el_spm);
        if dim==3
            figure
            [u_var3d_use] = user_scalarmod3D(u_vars3D, el_myplot);
            colmax=max(u_var3d_use(:));
            colmin=min(u_var3d_use(:));
            if dimtoslice==1
                numslides=length(u_var3d_use(1,:,1));
                for myi=1:slidenums+1
                    ii=(myi-1)*floor(numslides/slidenums)+1;
                    clf reset
                    [newx, newy, newu] = rearrangesol(ys3D,zs3D,reshape(u_var3d_use(:,ii,:),length(u_var3d_use(:,1,1)),[])');
                    showsol_gen(newx,newy,newu,1,colmin,colmax)
                    display(['Showing slice #', num2str(ii), ' of ', num2str(numslides), ' total slices.  x=', num2str(xs3D(ii))])
                    if waitforme==0
                        pause
                    else
                        pause(waitforme)
                    end
                end
            elseif dimtoslice==2
                numslides=length(u_var3d_use(:,1,1));
                for myi=1:slidenums+1
                    ii=(myi-1)*floor(numslides/slidenums)+1;
                    clf reset
                    [newx, newy, newu] = rearrangesol(xs3D,zs3D,reshape(u_var3d_use(ii,:,:),length(u_var3d_use(1,:,1)),[])');
                    showsol_gen(newx,newy,newu,1,colmin,colmax)
                    display(['Showing slice #', num2str(ii), ' of ', num2str(numslides), ' total slices.  y=', num2str(ys3D(ii))])
                    if waitforme==0
                        pause
                    else
                        pause(waitforme)
                    end                    
                end
            else
                numslides=length(u_var3d_use(1,1,:));
                for myi=1:slidenums+1
                    ii=(myi-1)*floor(numslides/slidenums)+1;                    
                    clf reset
                    [newx, newy, newu] = rearrangesol(xs3D,ys3D,reshape(u_var3d_use(:,:,ii),length(u_var3d_use(:,1,1)),[]));         
                    showsol_gen(newx,newy,newu,1,colmin,colmax)                    
                    display(['Showing slice #', num2str(ii), ' of ', num2str(numslides), ' total slices.  z=', num2str(zs3D(ii))])
                    if waitforme==0
                        pause
                    else
                        pause(waitforme)
                    end
                end
            end
        end
    end
    
    if docoef<2
    [xs, ys, u_vars] = user_readallvars(el_myplot_comps, el_filebase, el_station_num, el_spm);
    el_gen_var = char(el_myplot_comps(gridvar));
    end
    
    if el_cleanup==1 && forceno2Dplots==0
        figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    end
    
    if docoef<2
    [u_var_use] = user_scalarmod(u_vars, xs, ys, el_myplot);
    end
    
    if el_twodiff==1
        [xs2, ys2, u_vars2] = user_readallvars(el_myplot_comps, el_filebase2, el_station_num2, el_spm);
        if scalarnum==0
            [u_var_use2] = user_scalarmod(u_vars2, xs2, ys2, el_myplot);
        elseif scalarnum>0
            u_var_use2(:,:,1) = u_vars2(:,:,scalarnum);
        end
        
        delx  =  xs(2) -  xs(1);
        delx2 = xs2(2) - xs2(1);
        if delx>delx2
            stp1=1;
            stp2=round(delx/delx2);
        elseif delx<delx2
            stp1=round(delx2/delx);
            stp2=1;
            xs=xs2;
            ys=ys2;
        else
            stp1=1;
            stp2=1;
        end
        u_var_use = u_var_use(1:stp1:end,1:stp1:end,:) - u_var_use2(1:stp2:end,1:stp2:end,:);
    end
    
    if any(vectornum==0)
        [u_vec,v_vec] = user_vectormod(u_vars, xs, ys, el_myplot);
    elseif all(vectornum>0)
        u_vec(:,:) = u_vars(:,:,vectornum(1));
        v_vec(:,:) = u_vars(:,:,vectornum(2));        
    end
      
    if dovec==0 && all(vectornum>=0)
        addvec=1;
    else
        addvec=0;
    end
    
    if docoef==2
        numplots=0;
        addvec=0;
        docoef=1;
        dogrid=0;
        dodom=0;
        dostat=0;
        el_j_mx  = coefjs(2);
        el_jcs = coefjs(1);
    end
    
    if stackhorz==1
        subx=1+dostat;
        suby=numplots+addvec+docoef+dogrid+dodom;
    else
        subx=numplots+addvec+docoef+dogrid+dodom+dostat;
        suby=1;
    end

    if forceno2Dplots==0
    for ii=1:numplots
        if el_cleanup==1
            subplot(subx,suby,ii)
        end
        showsol_gen(xs, ys, u_var_use(:,:,ii),0,1,0)
        if varmaxes(1)>varmines(1)
            caxis([varmines(ii) varmaxes(ii)])
        end
        if not(isempty(vartitles))
            title(vartitles(ii),'FontSize',18);
        end
        if dovec==ii
            hold on
            showvec_gen(xs,ys,u_vec,v_vec)
            hold off
        end
        makepretty
    end
    if addvec==1
        subplot(subx,suby,numplots+1)
        cmax=1;
        cmin=0;
        showvec_gen(xs,ys,u_vec,v_vec)
        makepretty
    end
    
    if docoef==1
        subplot(subx,suby,numplots+addvec+docoef)
        showcoef_gen(el_jcs,el_spm,el_filebase,el_station_num,char(el_myplot_comps(1)))
        if not(isempty(vartitles))
            title('Coefficients','FontSize',18);
        end
        makepretty
    end
            
    if dodom==1
        subplot(subx,suby,numplots+addvec+docoef+dodom)
        if plotdom==1
            showdom_gen(el_jcs,el_spm,el_filebase,el_station_num)
        else
            showcoef_gen(el_jcs,el_spm,el_filebase,el_station_num,'DOMAINFORMATLAB')
        end
        if not(isempty(vartitles))
            title('Domain Decomposition','FontSize',18);
        end        
        makepretty
    end
    
    if dodom==2
        subplot(subx,suby,numplots+addvec+docoef+1)
        showcoef_gen(el_jcs,el_spm,el_filebase,el_station_num,'DOMAINFORMATLAB')
        if not(isempty(vartitles))
            title('Domain Decomposition','FontSize',18);
        end            
        makepretty
        subplot(subx,suby,numplots+addvec+docoef+2)
        showdom_gen(el_jcs,el_spm,el_filebase,el_station_num)
        if not(isempty(vartitles))
            title('Domain Decomposition','FontSize',18);
        end            
        makepretty
    end
    
    if dogrid==1
        subplot(subx,suby,numplots+addvec+docoef+dodom+dogrid)
        showgrid_gen(el_jcs,el_watchit,el_spm,el_filebase,el_station_num,el_gen_var)
        if not(isempty(vartitles))
            title('Grid','FontSize',18);
        end            
        makepretty
    end
    
    if dostat==1
        if stackhorz==1
            iii=subx+1:2*subx;            
        else
            iii=suby;            
        end
        subplot(subx,suby,iii)
        [timeout, varsout, breaks] = showme_statread(el_filebase,2,5,4,22,time);
        bi=1; %variable number to plot
        plot(timeout(breaks(bi):breaks(bi+1)-1),varsout(breaks(bi):breaks(bi+1)-1))
        set(gca,'FontSize',16)
        %outerpos = get(gca,'Position');
        %set(gca,'Position',outerpos+axesshift)
        makepretty
    end
    
    if el_saveit==1
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat('plots/Beau/',el_filebase,'_',savestr,'_',num2str(el_station_num));
    %    curstr=strcat('plots/',el_filebase,'_',savestr,'_',num2str(el_station_num),'.fig');
    %    saveas(gcf,curstr)
    %    curstr=[curstr, '.png' ];
    %    saveas(gcf,curstr)
    %    print('-dpng','-zbuffer','-r300',curstr)
    %    print('-dpng','-zbuffer',curstr)
    %    print('-dpng',curstr)
        
        print ('-depsc2', [curstr, '.eps' ])

      %  saveas(gcf,[curstr,'.fig'])
        %savefig(curstr, 'eps')
        %savefig(curstr, 'png', '-r120')
        
    end
    end
      
    if numxlines>0
        if stackhorz==1
            subx=1;
            suby=numplots;
        else
            subx=numplots;
            suby=1;
        end
        figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        for ii=1:numplots
            subplot(subx,suby,ii)
            plotxlines(xs,ys,u_var_use(:,:,ii),numxlines,ii==numplots);
            makepretty
        end
    end
    
    if numylines>0
        if stackhorz==1
            subx=1;
            suby=numplots;
        else
            subx=numplots;
            suby=1;
        end
        figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        for ii=1:numplots
            subplot(subx,suby,ii)
            plotylines(xs,ys,u_var_use(:,:,ii),numylines,ii==numplots)
            makepretty
        end
    end
    
%___________________________________________________________________________________________    
%___________________________________________________________________________________________    
    
    
    function [list_out] = varlist(listname)
        if strcmp(listname,'rho')
            list_out={'Density_rho'};
        elseif strcmp(listname,'rhou')
            list_out={'X_Momentum'};
        elseif strcmp(listname,'rhov')
            list_out={'Y_Momentum'};  
        elseif strcmp(listname,'rhow')
            list_out={'Z_Momentum'};  
        elseif strcmp(listname,'rhoe')
            list_out={'E_Total'}; 
        elseif strcmp(listname,'P')
            list_out={'Pressure'};     
        elseif strcmp(listname,'rhoY')
            list_out={'Species_Scalar_1'};              
        elseif strcmp(listname,'T')
            list_out={'Temperature'};              
        elseif strcmp(listname,'u')
            list_out={'Density_rho', 'X_Momentum'};
            scalarnum = 0;
        elseif strcmp(listname,'v')
            list_out={'Density_rho', 'Y_Momentum'}; 
            scalarnum = 0;
        elseif strcmp(listname,'w')
            list_out={'Density_rho', 'Z_Momentum'}; 
            scalarnum = 0;            
        elseif strcmp(listname,'uon')
            list_out={'X_Velocity'};
        elseif strcmp(listname,'von')
            list_out={'Y_Velocity'}; 
        elseif strcmp(listname,'won')
            list_out={'Z_Velocity'}; 
        elseif strcmp(listname,'e')
            list_out={'Density_rho', 'E_Total'}; 
            scalarnum = 0;
        elseif strcmp(listname,'Y')
            list_out={'Density_rho', 'Species_Scalar_1'};               
            scalarnum = 0;
        elseif strcmp(listname,'X')
            list_out={'Density_rho', 'Species_Scalar_1'};               
            scalarnum = 0;
        elseif strcmp(listname,'RT')
            list_out={'Density_rho','Pressure'};               
            scalarnum = 0; 
        elseif strcmp(listname,'sos')
            list_out={'Density_rho','Pressure'};               
            scalarnum = 0; 
        elseif strcmp(listname,'Ma') || strcmp(listname,'iMa')
            list_out={'Density_rho','Pressure', 'X_Momentum', 'Y_Momentum'};               
            scalarnum = 0; 
        elseif strcmp(listname,'GradY')
            list_out={'GradY_1'};               
        elseif strcmp(listname,'MassFrac')
            list_out={'Mass_Frac_1'};               
        elseif strcmp(listname,'NormS')
            list_out={'NormS'};               
        elseif strcmp(listname,'MagVort')
            list_out={'MagVort'};               
        elseif strcmp(listname,'temp')
            list_out={'Density_rho', 'Species_Scalar_1','Pressure'};               
            scalarnum = 0; 
        elseif strcmp(listname,'adaptvars')
            list_out={'Temperature', 'X_Velocity','Y_Velocity','Mass_Frac_1','MagVort','NormS','GradY_1'};               
            scalarnum = 0; 
        elseif strcmp(listname,'allrhovars')
            list_out={'Density_rho', 'X_Momentum','Y_Momentum','E_Total','Species_Scalar_1','Pressure'};               
            scalarnum = 0;            
        elseif strcmp(listname,'allvars')
            list_out={'Density_rho', 'X_Momentum','Y_Momentum','E_Total','Species_Scalar_1','Pressure'};               
            scalarnum = 0;            
        elseif strcmp(listname,'myvort') || strcmp(listname,'myvortn') || strcmp(listname,'uv')
            list_out={'Density_rho','X_Momentum','Y_Momentum'};
            scalarnum = 0;
        elseif strcmp(listname,'Ymyvortn')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            vectornum = [0 0];
        elseif strcmp(listname,'XVG') || strcmp(listname,'rhoXVG') 
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
        elseif strcmp(listname,'myYVG')
            list_out={'Mass_Frac_1','MagVort'};
            scalarnum = 0;
            dogrid = 1;  
        elseif strcmp(listname,'YVG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;          
        elseif strcmp(listname,'rhovelvec')
            list_out={'Density_rho','X_Momentum','Y_Momentum'};
            scalarnum = 1;            
            vectornum = [0 0];
        elseif strcmp(listname,'KE2D')
            list_out={'Density_rho','X_Momentum','Y_Momentum'};
            scalarnum = 0;
        elseif strcmp(listname,'KE3D')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Z_Momentum'};       
            scalarnum = 0;
        else
            list_out={'Density_rho'};
        end
    end

    function [u_var_out] = user_scalarmod(u_vars_in, xx, yy, listname)
        if scalarnum==0
            delx=xx(2)-xx(1);
            dely=yy(2)-yy(1);
            if strcmp(listname,'myvort') || strcmp(listname,'myvortn')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                
                u_var_out(:,:,1)=uu;
                u_var_out(:,3:end-2,1) = (vv(:,1:end-4)/6 - 4/3*vv(:,2:end-3) +  4/3*vv(:,4:end-1) - vv(:,5:end)/6)/2/delx;
                u_var_out(:,1,1) = (vv(:,2)-vv(:,1))/delx;
                u_var_out(:,2,1) = (vv(:,3)-vv(:,1))/2/delx;
                u_var_out(:,end-1,1) = (vv(:,end)-vv(:,end-2))/2/delx;
                u_var_out(:,end,1) = (vv(:,end)-vv(:,end-1))/delx;
                
                u_var_out(3:end-2,:,1) = u_var_out(3:end-2,:,1) - (uu(1:end-4,:)/6 - 4/3*uu(2:end-3,:) +  4/3*uu(4:end-1,:) - uu(5:end,:)/6)/2/dely;
                u_var_out(1,:,1) = u_var_out(1,:,1) - (uu(2,:)-uu(1,:))/dely;
                u_var_out(2,:,1) = u_var_out(2,:,1) - (uu(3,:)-uu(1,:))/2/dely;
                u_var_out(end-1,:,1) = u_var_out(end-1,:,1) - (uu(end,:)-uu(end-2,:))/2/dely;
                u_var_out(end,:,1) = u_var_out(end,:,1) - (uu(end,:)-uu(end-1,:))/dely;
                if strcmp(listname,'myvortn')
                    u_var_out=-u_var_out;
                end
            elseif strcmp(listname,'Ymyvortn') || strcmp(listname,'YVG') || strcmp(listname,'XVG') || strcmp(listname,'rhoXVG')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                
                u_var_out(:,:,1)=u_vars_in(:,:,4)./u_vars_in(:,:,1);
                if strcmp(listname,'XVG') || strcmp(listname,'rhoXVG')
                    u_var_out(:,:,1) = u_var_out(:,:,1)/(1+At)./(u_var_out(:,:,1)/(1+At)+(1.0-u_var_out(:,:,1))/(1-At));
                end
                u_var_out(:,:,2)=uu;
                u_var_out(:,3:end-2,2) = (vv(:,1:end-4)/6 - 4/3*vv(:,2:end-3) +  4/3*vv(:,4:end-1) - vv(:,5:end)/6)/2/delx;
                u_var_out(:,1,2) = (vv(:,2)-vv(:,1))/delx;
                u_var_out(:,2,2) = (vv(:,3)-vv(:,1))/2/delx;
                u_var_out(:,end-1,2) = (vv(:,end)-vv(:,end-2))/2/delx;
                u_var_out(:,end,2) = (vv(:,end)-vv(:,end-1))/delx;
                
                u_var_out(3:end-2,:,2) = u_var_out(3:end-2,:,2) - (uu(1:end-4,:)/6 - 4/3*uu(2:end-3,:) +  4/3*uu(4:end-1,:) - uu(5:end,:)/6)/2/dely;
                u_var_out(1,:,2) = u_var_out(1,:,2) - (uu(2,:)-uu(1,:))/dely;
                u_var_out(2,:,2) = u_var_out(2,:,2) - (uu(3,:)-uu(1,:))/2/dely;
                u_var_out(end-1,:,2) = u_var_out(end-1,:,2) - (uu(end,:)-uu(end-2,:))/2/dely;
                u_var_out(end,:,2) = u_var_out(end,:,2) - (uu(end,:)-uu(end-1,:))/dely;
                if strcmp(listname,'rhoXVG')
                    u_var_out(:,:,3) = u_var_out(:,:,2);
                    u_var_out(:,:,2) = u_vars_in(:,:,1);
                end
            elseif strcmp(listname,'RT')
                u_var_out(:,:,1) = u_vars_in(:,:,2)./u_vars_in(:,:,1);
            elseif strcmp(listname,'sos')
                u_var_out(:,:,1) = sqrt(gamma*u_vars_in(:,:,2)./u_vars_in(:,:,1));
            elseif strcmp(listname,'Ma')
                u_var_out(:,:,1) = sqrt(gamma*u_vars_in(:,:,2)./u_vars_in(:,:,1));
                u_var_out(:,:,1) = max(abs(u_vars_in(:,:,3)),abs(u_vars_in(:,:,4)))./u_vars_in(:,:,1)./u_var_out(:,:,1);
            elseif strcmp(listname,'iMa')
                u_var_out(:,:,1) = sqrt(u_vars_in(:,:,2)./u_vars_in(:,:,1));
                u_var_out(:,:,1) = max(abs(u_vars_in(:,:,3)),abs(u_vars_in(:,:,4)))./u_vars_in(:,:,1)./u_var_out(:,:,1);
            elseif strcmp(listname,'temp')
                u_var_out(:,:,1) = u_vars_in(:,:,3)./(u_vars_in(:,:,2)*(1/(1+At)-1/(1-At))+u_vars_in(:,:,1)/(1-At));
            elseif strcmp(listname,'X')
                u_var_out(:,:,1) = u_vars_in(:,:,2)/(1+At)./(u_vars_in(:,:,2)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,2))/(1-At));
            elseif strcmp(listname,'KE2D')
                u_var_out(:,:,1) = u_vars_in(:,:,2).^2 + u_vars_in(:,:,3).^2;
            elseif strcmp(listname,'uv')
                u_var_out(:,:,1) = u_vars_in(:,:,2)./u_vars_in(:,:,1);
                u_var_out(:,:,2) = u_vars_in(:,:,3)./u_vars_in(:,:,1);
            elseif strcmp(listname,'KE3D')
                u_var_out(:,:,1) = u_vars_in(:,:,2).^2 + u_vars_in(:,:,3).^2 + u_vars_in(:,:,4).^2;
            elseif strcmp(listname,'allrhovars') || strcmp(listname,'adaptvars') || strcmp(listname,'myYVG')
                u_var_out(:,:,:) = u_vars_in(:,:,:);
            elseif strcmp(listname,'allvars')
                u_var_out(:,:,1) = u_vars_in(:,:,1);
                for iji=2:6
                    u_var_out(:,:,iji) = u_vars_in(:,:,iji)./u_vars_in(:,:,1);
                end
            else
                u_var_out(:,:,1) = u_vars_in(:,:,2)./u_vars_in(:,:,1);
            end
            numplots=length(u_var_out(1,1,:));
        else
            u_var_out(:,:,1) = u_vars_in(:,:,1);
            numplots=1;
        end
    end

    function [u_out,v_out] = user_vectormod(u_vars_in, xx, yy, listname)
        u_out = u_vars_in(:,:,2)./u_vars_in(:,:,1);
        v_out = u_vars_in(:,:,3)./u_vars_in(:,:,1);
        
        if flipxy==1
            u_tmp = u_out;
            u_out = v_out;
            v_out = u_tmp;
        end
    end

    function [u_var_out] = user_scalarmod3D(u_vars_in, listname)
        if scalarnum==0
            if strcmp(listname,'X')
                u_var_out(:,:,:,1) = u_vars_in(:,:,:,2)/(1+At)./(u_vars_in(:,:,:,2)/(1+At)+(u_vars_in(:,:,:,1)-u_vars_in(:,:,:,2))/(1-At));
            else
                u_var_out(:,:,:,1) = u_vars_in(:,:,:,2)./u_vars_in(:,:,:,1);
            end
            numplots=length(u_var_out(1,1,1,:));
        else
            u_var_out(:,:,:,1) = u_vars_in(:,:,:,1);
            numplots=1;
        end   
    end


%___________________________________________________________________________________________    
%___________________________________________________________________________________________    
%___________________________________________________________________________________________    
       
    function [xs_out, ys_out, u_vars_out] = user_readallvars(list_in, filebase, station_num, spm)
        file=strcat(filebase,'.');
        nvars=length(list_in);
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
        if j_maxes<=0
            j_maxes=20;
        end
        j_range = [0 j_maxes];
        
        for i=1:casefoldersup
            cd('..')
        end
        for i=1:nvars
            [u_var,x,y,z,nx,ny,nz,dim,time] = inter3d(file,eps,bounds,char(list_in(i)),j_range,station_num,spm);
            if i==1
                if dim==2
                    xs_out=x;
                    ys_out=y;
                else
                    if dimtoslice==1
                        xs_out=y;
                        ys_out=z;
                    elseif dimtoslice==2
                        xs_out=x;
                        ys_out=z;
                    else
                        xs_out=x;
                        ys_out=y;
                    end
                end
                if flipxy==1
                    xs_tmp=xs_out;
                    xs_out=ys_out;
                    ys_out=xs_tmp;
                end
                if loopx==1
                    xs_out=[xs_out; xs_out(2:end)+xs_out(end)-xs_out(1)];
                end
                if loopy==1
                    ys_out=[ys_out; ys_out(2:end)+ys_out(end)-ys_out(1)];
                end
            end
            if dim==2
                u_temp=u_var;
            else
                if dimtoslice==1
                    u_temp=reshape(u_var(:,slicenum,:),length(u_var(:,1,1)),[])';
                elseif dimtoslice==2
                    u_temp=reshape(u_var(slicenum,:,:),length(u_var(1,:,1)),[])';
                else
                    u_temp=reshape(u_var(:,:,slicenum),length(u_var(:,1,1)),[]);
                end
            end

            if flipxy==1
                u_temp=u_temp';
            end
            if loopx==1
                u_temp=[u_temp  u_temp(:,2:end)];
            end
            if loopy==1
                u_temp=[u_temp; u_temp(2:end,:)];
            end
            if i==1
                u_vars_out = zeros([size(u_temp) nvars]);
            end
            u_vars_out(:,:,i) = u_temp;
        end
        cd(local_dir)
    end

    function [xs_out, ys_out, zs_out, u_vars_out] = user_readallvars3D(list_in, filebase, station_num, spm)
        file=strcat(filebase,'.');
        nvars=length(list_in);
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
        if j_maxes<=0
            j_maxes=20;
        end
        j_range = [0 j_maxes];
        
        for i=1:casefoldersup
            cd('..')
        end
        for i=1:nvars
            [u_var,xs_out,ys_out,zs_out,nx,ny,nz,dim,time] = inter3d(file,eps,bounds,char(list_in(i)),j_range,station_num,spm);
            if dim~=3
                xs_out=0;
                ys_out=0;
                zs_out=0;
                u_vars_out=0;
                cd(local_dir)
                return
            end
            if i==1
                u_vars_out = zeros([size(u_var) nvars]);
            end
            u_vars_out(:,:,:,i) = u_var;
        end
        cd(local_dir)
    end

    function [x_out, y_out, u_out] = rearrangesol(x_in,y_in,u_in)
        if flipxy==1
            y_out=x_in;
            x_out=y_in;
        else
            x_out=x_in;
            y_out=y_in;            
        end
        if loopx==1
            x_out=[x_out; x_out(2:end)+x_out(end)-x_out(1)];
        end
        if loopy==1
            y_out=[y_out; y_out(2:end)+y_out(end)-y_out(1)];
        end
        if flipxy==1
            u_out=u_in';
        else
            u_out=u_in;
        end
        if loopx==1
            u_out=[u_out  u_out(:,2:end)];
        end
        if loopy==1
            u_out=[u_out; u_out(2:end,:)];
        end
    end

    function showsol_gen(x_v, y_v, u_v, doingslideshow, cmin, cmax)
        az=0;
        el=90;
        if rotateit==1
            az=90;
            el=270;
        end
        if cmin>=cmax
            cmin=min(min(u_v));
            cmax=max(max(u_v));
            if( cmin == cmax )
                cmin = cmin -1;
                cmax = cmax +1;
            end
        end
        if docont==1
            contourf(x_v,y_v,u_v,20,'LineColor','none');  %PLOTTING
        elseif docont==2
            mycontourf(x_v,y_v,u_v,20);  %PLOTTING
        else
            surface(x_v,y_v,u_v);  %PLOTTING
            shading interp;
        end
        set(gcf,'renderer','zbuffer');
        xmin=min(x_v);
        xmax=max(x_v);
        ymin=min(y_v);
        ymax=max(y_v);
        set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        minlen=min((xmax-xmin),(ymax-ymin));
        xasp=(xmax-xmin)/minlen;
        yasp=(ymax-ymin)/minlen;
        zasp=1;%(cmax-cmin)/minlen;
        if doasp==1
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp]);
        end
        view(az,el);
        mypos=get(gca,'Position');
        if colorbarloc~=0
            colorbar(colorbarloc);
        end
        set(gca,'clim',[cmin,cmax]);
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        if doingslideshow==0
            outerpos = get(gca,'Position');
            set(gca,'Position',outerpos+axesshift)
        end
    end

    function showvec_gen(x_v,y_v,u_v,v_v)
        az=0;
        el=90;
        if rotateit==1
            az=90;
            el=270;
        end
        if xjmp==0
            if xpts==0
                xstp=1;
            else
                xstp=max(floor((length(x_v)-1)/xpts),1);
            end
        else
            xstp=xjmp;
        end
        if yjmp==0
            if ypts==0
                ystp=1;
            else
                ystp=max(floor((length(y_v)-1)/ypts),1);
            end
        else
            ystp=yjmp;
        end
        if docont>0
            quiver(x_v(1:xstp:end),y_v(1:ystp:end),u_v(1:ystp:end,1:xstp:end),v_v(1:ystp:end,1:xstp:end),'k','LineWidth',2);  %PLOTTING
        else
            [myXX, myYY] =meshgrid(x_v(1:xstp:end),y_v(1:ystp:end));
            myZZ=ones(size(myXX))*cmax+1;
            quiver3(myXX,myYY,myZZ,u_v(1:ystp:end,1:xstp:end),v_v(1:ystp:end,1:xstp:end),zeros(size(u_v(1:ystp:end,1:xstp:end))),'k','LineWidth',2)  %PLOTTING
        end
        caxis([cmin cmax]);
        set(gcf,'renderer','zbuffer');
        xmin=min(x_v);
        xmax=max(x_v);
        ymin=min(y_v);
        ymax=max(y_v);
        set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        minlen=min((xmax-xmin),(ymax-ymin));
        yasp=(ymax-ymin)/minlen;
        xasp=(xmax-xmin)/minlen;
        zasp=1;%(cmax-cmin)/minlen;
        if doasp==1
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp]);
        end
        view(az,el);
        mypos=get(gca,'Position');
        if colorbarloc~=0
            colorbar(colorbarloc);
        end
        set(gca,'clim',[cmin,cmax]);
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)
    end

    function showgrid_gen(jcs,watchit,spm,filebase,iter,genname)
        %plot grid in variable colors
        %written by Scot Reckinger
        %___________________________________________________________________________________________
        %INPUTS
        % jcs       - list of minimum levels for plotting in ascending order... put zero in places where you want to skip a color
        % j_mx_grid - maximum level for plotting grid (basically a bound on the highest color level)
        % watchit   - set 1 to pause at all color levels so that the levels
        % can be "watched"... set 0 to do all color levels (no pausing)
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
        az=0;
        el=90;
        if rotateit==1
            az=90;
            el=270;
        end
        x0=[0 0 0 200];
        n0=[[0 0 1]' [0 0 -1]'];
        
        station_num=iter;
        
        plot_component=genname;
        if el_foundjmx==0
            findjmx(spm,filebase,iter,genname)
        end
        
        cd(local_dir)
        
        jcs(jcs>el_j_mx) = 0;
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
        myjcs=[myjcs el_j_mx+1];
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
                plot(el_xmax+1,el_ymax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
                if j_max==j_min
                    tempstr=['level ' num2str(j_max)];
                else
                    tempstr=['levels ' strcat(num2str(j_min),'-',num2str(j_max))];
                end
                forleg(1:length(tempstr),legiter)=tempstr;
                legiter=legiter+1;
                hold on
            end
        end
        
        for i=1:casefoldersup
            cd('..')
        end
        for curc=1:clevs
            j_min=myjcs(curc);
            j_max=myjcs(curc+1)-1;
            if j_max == 0
                j_max = -1;
            end
            if j_max>=j_min
                [xstm,ystm,zstm,cstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time, np] ...
                    = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spm);
                [xstm_p,ystm_p,cstm_p,xmin_p,xmax_p,ymin_p,ymax_p] = find_plotstems(xstm,ystm,zstm,cstm,dim,xmin,xmax,ymin,ymax,zmin,zmax);
                
                minlen=min((xmax_p-xmin_p),(ymax_p-ymin_p));
                yasp=(ymax_p-ymin_p)/minlen;
                xasp=(xmax_p-xmin_p)/minlen;
                zasp=1;
                
                plot(xstm_p,ystm_p,dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))  %PLOTTING
                if doasp==1
                    set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
                end
                set(gca,'xlim',[xmin_p,xmax_p],'ylim',[ymin_p,ymax_p]);
                set(gca,'FontSize',16)
                
            end
            hold on
            view(az,el)
            set(gca,'FontSize',16)
            if watchit
                pause
            end
        end
        cd(local_dir)
        mypos=get(gca,'Position');
        if legendloc~=0
            hleg=legend(forleg','Location',legendloc);
            %set(hleg,'Interpreter','latex');
        end
        set(gca,'FontSize',16)
        hold off
        set(gca,'Position',mypos);    
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)        
    end

    function showdom_gen(jcs,spm,filebase,iter)
        %plot grid in variable colors
        %written by Scot Reckinger
        %___________________________________________________________________________________________
        %INPUTS
        % jcs       - list of minimum levels for plotting in ascending order... put zero in places where you want to skip a color
        % j_mx_grid - maximum level for plotting grid (basically a bound on the highest color level)
        % watchit   - set 1 to pause at all color levels so that the levels
        % can be "watched"... set 0 to do all color levels (no pausing)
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
        %___________________________________________________________________________________________
        
        file=strcat(filebase,'.');
        
        genname='DOMAINFORMATLAB';
        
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
        az=0;
        el=90;
        if rotateit==1
            az=90;
            el=270;
        end
        x0=[0 0 0 200];
        n0=[[0 0 1]' [0 0 -1]'];
        
        station_num=iter;
        
        plot_component=genname;
        if el_foundjmx==0
            findjmx(spm,filebase,iter,genname)
        end
        
        cd(local_dir)
        
        jcs(jcs>el_j_mx) = 0;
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
        myjcs=[myjcs el_j_mx+1];
        clevs=sum(jcs>0);
        
        numcolorints=ceil(np/6);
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
        
        for curn=1:np
            plot(el_xmax+1,el_ymax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curn,:),'MarkerFaceColor',rgbarray(curn,:))
            tempstr=['proc. ' num2str(curn)];
            forleg(1:length(tempstr),legiter)=tempstr;
            legiter=legiter+1;
            hold on
        end
        
        for i=1:casefoldersup
            cd('..')
        end
        for curc=1:clevs
            j_min=myjcs(curc);
            j_max=myjcs(curc+1)-1;
            if j_max == 0
                j_max = -1;
            end
            if j_max>=j_min
                [xstm,ystm,zstm,cstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time, np] ...
                    = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spm);
                [xstm_p,ystm_p,cstm_p,xmin_p,xmax_p,ymin_p,ymax_p] = find_plotstems(xstm,ystm,zstm,cstm,dim,xmin,xmax,ymin,ymax,zmin,zmax);              
                minlen=min((xmax_p-xmin_p),(ymax_p-ymin_p));
                yasp=(ymax_p-ymin_p)/minlen;
                xasp=(xmax_p-xmin_p)/minlen;
                zasp=1;
                
                for curn=1:np
                    nmask=abs(cstm_p+1-curn)<1.0e-1;
                    plot(xstm_p(nmask),ystm_p(nmask),dotorcircle,'Markersize',szs(curc),'MarkerEdgeColor',rgbarray(curn,:),'MarkerFaceColor',rgbarray(curn,:))  %PLOTTING
                    hold on
                end
                if doasp==1
                    set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
                end
                set(gca,'xlim',[xmin_p,xmax_p],'ylim',[ymin_p,ymax_p]);
                set(gca,'FontSize',16)
            end
            hold on
            view(az,el)
            set(gca,'FontSize',16)
        end
        cd(local_dir)
        mypos=get(gca,'Position');
        if domlegendloc~=0
            hleg=legend(forleg','Location',domlegendloc);
            %set(hleg,'Interpreter','latex');
        end
        set(gca,'FontSize',16)
        hold off
        set(gca,'Position',mypos);    
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)        
    end

    function showcoef_gen(jcs,spm,filebase,iter,genname)
        maxsz=4;  %maximum marker size... I like 4
        minsz=1;  %minimum marker size... I like 1
        dotorcircle='o'; %  'o' or '.'... or whatever marker you want to plot
        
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
        az=0;
        el=90;
        if rotateit==1
            az=90;
            el=270;
        end
        x0=[0 0 0 200];
        n0=[[0 0 1]' [0 0 -1]'];
        
        station_num=iter;
        
        plot_component=genname;
        if el_foundjmx==0
            findjmx(spm,filebase,iter,genname)
        end
        
        jcs(jcs>el_j_mx) = 0;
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
        myjcs=[myjcs el_j_mx+1];
        clevs=sum(jcs>0);
        
        if clevs==1
            szs(1)=maxsz;
        else
            if maxsz==minsz
                szs(1:clevs)=maxsz;
            else
                szs=maxsz:(minsz-maxsz)/(clevs-1):minsz;
            end
        end
        
        for i=1:casefoldersup
            cd('..')
        end
        j_min=min(myjcs);
        j_max=max(myjcs);
        [xstm,ystm,zstm,cstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time, np] ...
            = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spm);
        [xstm_p,ystm_p,cstm_p,xmin_p,xmax_p,ymin_p,ymax_p] = find_plotstems(xstm,ystm,zstm,cstm,dim,xmin,xmax,ymin,ymax,zmin,zmax);
        numpts=length(xstm_p);
        curpts=1;
        if clevs==1
            xstm_plot = xstm_p;
            ystm_plot = ystm_p;
            cstm_plot = cstm_p;
            sstm_plot = zeros(1,numpts) + szs(1)^2;
        else
            xstm_plot=zeros(1,numpts);
            ystm_plot=zeros(1,numpts);
            cstm_plot=zeros(1,numpts);
            sstm_plot=zeros(1,numpts);
            for curc=1:clevs
                j_min=myjcs(curc);
                j_max=myjcs(curc+1)-1;
                if j_max == 0
                    j_max = -1;
                end
                if j_max>=j_min
                    [xstm,ystm,zstm,cstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time, np] ...
                        = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spm);
                    [xstm_p,ystm_p,cstm_p,xmin_p,xmax_p,ymin_p,ymax_p] = find_plotstems(xstm,ystm,zstm,cstm,dim,xmin,xmax,ymin,ymax,zmin,zmax);
                    curlen=length(xstm_p);
                    xstm_plot(curpts:curpts+curlen-1)=xstm_p;
                    ystm_plot(curpts:curpts+curlen-1)=ystm_p;
                    cstm_plot(curpts:curpts+curlen-1)=cstm_p;
                    sstm_plot(curpts:curpts+curlen-1)=szs(curc)^2;
                    
                    curpts=curpts+curlen;
                end
            end
        end
        cd(local_dir)
        
        minlen=min((xmax_p-xmin_p),(ymax_p-ymin_p));
        yasp=(ymax_p-ymin_p)/minlen;
        xasp=(xmax_p-xmin_p)/minlen;
        zasp=1;
        
        
        scatter(xstm_plot,ystm_plot,sstm_plot,cstm_plot,dotorcircle,'filled')
        if doasp==1
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp])
        end
        set(gca,'xlim',[xmin_p,xmax_p],'ylim',[ymin_p,ymax_p]);
        set(gca,'FontSize',16)
        view(az,el)
        set(gca,'FontSize',16)
        mypos=get(gca,'Position');
        if colorbarloc~=0
            colorbar(colorbarloc);
        end
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)
    end

    function findjmx(spm,filebase,iter,genname)
        el_xmax=-1e10;
        el_xmin= 1e10;
        el_ymax=-1e10;
        el_ymin= 1e10;
        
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
        x0=[0 0 0 200];
        n0=[[0 0 1]' [0 0 -1]'];
        
        station_num=iter;
        
        plot_component=genname;
        foundjmx=0;
        jmxiter=1;
        
        delx=1.0e10;
        for i=1:casefoldersup
            cd('..')
        end
        while foundjmx==0
            j_min=jmxiter;
            j_max=jmxiter;
            [xstm,ystm,zstm,cstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time, np] ...
                = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spm);
            if isempty(xstm)
                el_j_mx=jmxiter-1;
                foundjmx=1;
            else
                jmxiter=jmxiter+1;
                if dim==3
                    if dimtoslice==1
                        stmsrt=sort(xstm);
                        xdiff=abs(stmsrt(2:end)-stmsrt(1:end-1));
                        if sum(xdiff>0)>0
                            mydel=min(xdiff(xdiff>0));
                            delx=min(delx,mydel);
                        end
                        el_xslice=max(min(xmin+(slicenum-1)*delx,xmax),xmin);
                        el_xmax=max(el_xmax,max(xstm));
                        el_ymax=max(el_ymax,max(ystm));
                        el_xmin=min(el_xmin,min(xstm));
                        el_ymin=min(el_ymin,min(ystm));
                    elseif dimtoslice==2
                        stmsrt=sort(ystm);
                        xdiff=abs(stmsrt(2:end)-stmsrt(1:end-1));
                        if sum(xdiff>0)>0
                            mydel=min(xdiff(xdiff>0));
                            delx=min(delx,mydel);
                        end
                        el_xslice=max(min(ymin+(slicenum-1)*delx,ymax),ymin);
                        el_xmax=max(el_xmax,max(xstm));
                        el_ymax=max(el_ymax,max(zstm));
                        el_xmin=min(el_xmin,min(xstm));
                        el_ymin=min(el_ymin,min(zstm));
                    else
                        stmsrt=sort(zstm);
                        xdiff=abs(stmsrt(2:end)-stmsrt(1:end-1));
                        if sum(xdiff>0)>0
                            mydel=min(xdiff(xdiff>0));
                            delx=min(delx,mydel);
                        end
                        el_xslice=max(min(zmin+(slicenum-1)*delx,zmax),zmin);
                        el_xmax=max(el_xmax,max(ystm));
                        el_ymax=max(el_ymax,max(zstm));
                        el_xmin=min(el_xmin,min(ystm));
                        el_ymin=min(el_ymin,min(zstm));
                    end
                else
                    el_xmax=max(el_xmax,max(xstm));
                    el_ymax=max(el_ymax,max(ystm));
                    el_xmin=min(el_xmin,min(xstm));
                    el_ymin=min(el_ymin,min(ystm));
                end
            end
        end
        cd(local_dir)
        el_foundjmx=1;
        if flipxy==1
            tmpmax=el_xmax;
            el_xmax=el_ymax;
            el_ymax=tmpmax;
            tmpmin=el_xmin;
            el_xmin=el_ymin;
            el_ymin=tmpmin;
        end
        if loopx==1
            el_xmax=2*el_xmax-el_xmin;
        end
        if loopy==1
            el_ymax=2*el_ymax-el_ymin;
        end
    end

    function [xstm_p,ystm_p,cstm_p,xmin_p,xmax_p,ymin_p,ymax_p] = find_plotstems(xstm,ystm,zstm,cstm,dim,xmin,xmax,ymin,ymax,zmin,zmax)
        el_xslice        
        if dim==3
            if dimtoslice==1
                mask=abs(xstm-el_xslice)<1.0e-10;
                xstm_p=ystm(mask);
                ystm_p=zstm(mask);
                cstm_p=cstm(mask);
                xmin_p=ymin;
                xmax_p=ymax;
                ymin_p=zmin;
                ymax_p=zmax;
            elseif dimtoslice==2
                mask=abs(ystm-el_xslice)<1.0e-10;
                xstm_p=xstm(mask);
                ystm_p=zstm(mask);
                cstm_p=cstm(mask);
                xmin_p=xmin;
                xmax_p=xmax;
                ymin_p=zmin;
                ymax_p=zmax;
            else
                mask=abs(zstm-el_xslice)<1.0e-10;
                xstm_p=xstm(mask);
                ystm_p=ystm(mask);
                cstm_p=cstm(mask);
                xmin_p=xmin;
                xmax_p=xmax;
                ymin_p=ymin;
                ymax_p=ymax;
            end
        else
            xstm_p=xstm;
            ystm_p=ystm;
            cstm_p=cstm;
            xmin_p=xmin;
            xmax_p=xmax;
            ymin_p=ymin;
            ymax_p=ymax;
        end
        if flipxy==1
            stm_tmp = xstm_p;
            xstm_p  = ystm_p;
            ystm_p  = stm_tmp;
            
            max_tmp = xmax_p;
            xmax_p  = ymax_p;
            ymax_p  = max_tmp;
            
            min_tmp = xmin_p;
            xmin_p  = ymin_p;
            ymin_p  = min_tmp;
        end
        if loopx==1
            xstm_p = [xstm_p xstm_p+xmax_p-xmin_p];
            ystm_p = [ystm_p ystm_p];
            cstm_p = [cstm_p cstm_p];
            xmax_p = 2*xmax_p-xmin_p;
        end
        if loopy==1
            xstm_p = [xstm_p xstm_p];
            ystm_p = [ystm_p ystm_p+ymax_p-ymin_p];
            cstm_p = [cstm_p cstm_p];
            ymax_p = 2*ymax_p-ymin_p;
        end
    end

    function [szs,rgbarray] = getszcol(numc,minsz,maxsz,maxcol)
        numcolorints=ceil(numc/6);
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
        if numc==1
            szs(1)=maxsz;
        else
            if maxsz==minsz
                szs(1:numc)=maxsz;
            else
                szs=maxsz:(minsz-maxsz)/(numc-1):minsz;
            end
        end
    end


    function plotxlines(xl,yl,ul,numl,doleg)
        maxsz=4;  %maximum line size... I like 4
        minsz=2;  %minimum line size... I like 2
        maxcol=0.8;  %  maximum scale for colors... 1 is max... I like 0.8
        
        [szs,rgbarray] = getszcol(numl,minsz,maxsz,maxcol);
        for jj=1:numl
            xind=min(max(round((length(xl)-1)/(abs(numl)-1)*(jj-1))+1,1),length(xl));
            centerline=xl(xind);
            plot(yl,ul(:,xind),'Color',rgbarray(jj,:),'LineWidth',szs(jj))
            tempstr=strcat('x=',num2str(centerline));
            forleg(1:length(tempstr),jj)=tempstr;
            hold on
        end
        hold off
        set(gca,'xlim',[min(yl) max(yl)])
        set(gca,'FontSize',16)
        mypos=get(gca,'Position');
        if doleg==1
            hleg = legend(forleg','Location','BestOutside');
            %set(hleg,'Interpreter','latex');
        end
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)
    end

    function plotylines(xl,yl,ul,numl,doleg)
        maxsz=4;  %maximum line size... I like 4
        minsz=2;  %minimum line size... I like 2
        maxcol=0.8;  %  maximum scale for colors... 1 is max... I like 0.8
        
        [szs,rgbarray] = getszcol(numl,minsz,maxsz,maxcol);
        for jj=1:numl
            yind=min(max(round((length(yl)-1)/(abs(numl)-1)*(jj-1))+1,1),length(yl));
            centerline=yl(yind);
            plot(xl,ul(yind,:),'Color',rgbarray(jj,:),'LineWidth',szs(jj))
            tempstr=strcat('y=',num2str(centerline));
            forleg(1:length(tempstr),jj)=tempstr;
            hold on
        end
        hold off
        set(gca,'xlim',[min(xl) max(xl)])
        set(gca,'FontSize',16)
        mypos=get(gca,'Position');
        if doleg==1
            hleg = legend(forleg','Location','BestOutside');
            %set(hleg,'Interpreter','latex');
        end
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)
    end

    function makepretty
        set(gca, ...
            'box','on', ...
            'tickdir','in', ...
            'ticklength',[0.02 0.02], ...
            'xminortick','on', ...
            'yminortick','on', ...
            'linewidth',2, ...
            'ygrid','off')
        set(gcf,'PaperPositionMode','auto','Color',[1,1,1])
    end
end
