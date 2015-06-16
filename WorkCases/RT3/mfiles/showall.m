function showall(el_cleanup,el_spm,el_twodiff,el_myplot,el_filebase,el_station_num,xmin,xmax,Ma,At)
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

el_jcs  = [1 3:20];   % jcs       - list of minimum levels for plotting in ascending order... put zero in places where you want to skip a color
el_foundjmx = 0;
el_xslice = 0.0;
el_watchit = 0; % watchit   - set 1 to pause at all color levels so that the levels can be "watched"... set 0 to do all color levels (no pausing)
el_saveit  = 1;  % saveit    - set 1 to save .fig... set 0 to not save figure
savestr = el_myplot;  %savestr: label to add to the filenames for saving
savefld = 'plots/';  %savestr: label to add to the filenames for saving

casefoldersup = 1; %number of folders to climb up to get to the root of the case
ppfoldersup = 3;   %number of folder to climb up to get to the trunk of the code

slicenum = 1;  %for 3d cases, slice number to plot
dimtoslice = 3; %dimension to be sliced in for 3d cases with slicenum not equal to 0
slideshow = 0;  %flip through domain if equal to 1 for 3d case... first var only
slidenums = 16;  %number of slides during slidshow, 0 to show all
waitforme = 0;  %set to length of pause during slideshow, otherwise set to zero to flip through manually

colorbarloc    = 'SouthOutside';  %location of colorbar, set to 0 to not display colorbar
legendloc      = 'EastOutside';  %location of legend, set to 0 to not display legend
domlegendloc   = 'EastOutside';  %location of legend for domain, set to 0 to not display legend
docont = 0; %set 1 to use contourf, set 2 to use mycontourf, set 0 to use surf

posfrac = [1 1];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1
axesshift = [0.00 0.00 0.00 0.00]% %[-0.085 0.00 0.02 0.00];  %relative shift applied to axes if centerting is needed... [left bottom width height]... normalized units, so width=1 uses the entire figure

bounds = [xmin xmax 0 1 0 1];
j_maxes = 4; %j_mx for scalar and vector zeros are reset to 20
coefjs = [4 4];%

scalarnum = 1; %variable number in el_myplot_comps of scalar to be plotted, set to 0 to call user_scalarmod, set <0 to not plot a scalar
vectornum = -[2,3]; %variable numbers in el_myplot_comps of vectors to be plotted, set to [0, 0] to call user_vectormod, set either number <0 to not plot a vector
numxlines  = -5; %number of x-lines to plot
numylines  = -17; %number of y-lines to plot
denslines  = 5; %number of density lines
avexline  = 0; %number of x-lines to plot
aveyline  = 0; %number of y-lines to plot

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
dogrid = 0;    %1 to do grid
dodom = 0;     %1 to do domain
dovec = 0;     %which subplot to put vector on, set =0 to give vector its own subplot
dostat = 0;    %1 to call user_statread function to plot stat
forceno2Dplots = 0;
dobgdens=0;
Xcont = 0;

plotdom = 1;   %1 to use plot for domain... 0 to use scatter, which can be more expensive, but faster
doasp = 1 ;    %1 to set true Aspect Ratio

gridvar = 1;   %number in list to use for grid, coef, domain, etc.

linesuby=3;
suby2D=0;
douvpoisson=1;

if strcmp(el_myplot,'YVTG')
    if el_station_num<200 %|| 1==1
        varmaxes = [1  1 10.29];
        varmines = [0 -1 10.282];
    elseif el_station_num<250
        varmaxes = [1  1 10.293];
        varmines = [0 -1 10.285];
    elseif el_station_num<275
        varmaxes = [1  1 10.296];
        varmines = [0 -1 10.288];
    else
        varmaxes = [1  1 10.42];
        varmines = [0 -1 10.05];
    end
elseif strcmp(el_myplot,'YVPG')
    if el_station_num<150 %|| 1==1
        varmaxes = [1  1  0.01];
        varmines = [0 -1 -0.01];
    elseif el_station_num<200
        varmaxes = [1  1  0.015];
        varmines = [0 -1 -0.005] ;
    elseif el_station_num<250
        varmaxes = [1  1 0.02];
        varmines = [0 -1 0.00] ;
    elseif el_station_num<275
        varmaxes = [1  1 0.025];
        varmines = [0 -1 0.005];
    else
        varmaxes = [1  1  0.20];
        varmines = [0 -1 -0.85];
    end
else
    varmaxes = -ones(1,100);
    varmines = -varmaxes;
end
vartitles ={};% {'Mass Fraction', 'Vorticity','Grid'};
%_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _

%At=0.9;%51020408;
%Ma=
Rep=20000;%1500;
delp=0.01;
gamma=1.4;
thresh=0.01;
normstuff=0;
bgstuff=1;

verth=1;%17;%4;%17;
horzh=1;%6;%2;%6;
space=0;%5;%1;%5;
%_ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _
Re=Rep*sqrt((1+At)/At);

numlineplots = 0;%-1;
deltasub=4;
subbuff=0;
getglobvar=0;
xasp=1;
yasp=1;
zasp=1;
densmax=0;
densmin=1;

Xmid=0.5;
Xtop=(1-thresh)*(1-delp)+thresh*delp;
Xbot=thresh*(1-delp)+(1-thresh)*delp;

oAt =At;
At=At/(1-2*delp);

showXlevs=0;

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
%scrsz=[0 0 1600 1200];
if length(axesshift)~=4
    axesshift=[0 0 0 0];
end
if length(posfrac)==2
    for ii=1:2
        posfrac(ii)=max(min(posfrac(ii),1),0);
    end
else
    posfrac=[1 1];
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

if getglobvar==1
    [xs2, ys2, globvar] = user_readallvars({'Pressure'}, el_filebase, 0, el_spm);
end

if docoef<2
    [xs, ys, u_vars] = user_readallvars(el_myplot_comps, el_filebase, el_station_num, el_spm);
    el_gen_var = char(el_myplot_comps(gridvar));
end

if el_cleanup==1 && forceno2Dplots==0 && el_saveit==1
    figure('Visible','off','Position',[0 0  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    %figure('Visible','off','Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
else
    if forceno2Dplots==0
        figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    end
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

if showXlevs==1
    getXlevs(ys, u_var_X)
end

if sum(dovec)==0 && all(vectornum>=0)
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
    subx=1+dostat+abs(numlineplots);
    suby=numplots+addvec+docoef+dogrid+dodom+dobgdens;
    nrp=suby;
    if abs(numlineplots)>0
        nop=subx-1;
    else
        nop=subx-1;
    end
else
    subx=numplots+addvec+docoef+dogrid+dodom+dostat+abs(numlineplots)+dobgdens;
    suby=1;
    nrp=subx;
    nop=0;
end
if suby2D>0
    subx=ceil(numplots/suby2D);
    suby=suby2D;
end

if forceno2Dplots==0
    for ii=1:numplots
        %if el_cleanup==1
            if suby2D>0
                subplot(subx,suby,ii)
            else
                whichsubplot(nrp,nop,deltasub,stackhorz,0,ii)
            end
        %end
        showsol_gen(xs, ys, u_var_use(:,:,ii),0,1,0)
        %if ii>1
        %    set(gca,'XTickLabel',[])
        %    set(gca,'YTickLabel',[])
        %end
        if varmaxes(ii)>varmines(ii)
            caxis([varmines(ii) varmaxes(ii)])
        end
        %if sum(Xcont)>0
        %    if Xcont(ii)==1
        %        hold on
        %        mycs=get(gca,'clim');
        %        showXcont_gen(xs, ys, u_var_X, mycs(2))
        %        hold off
        %    end
        %end
        if not(isempty(vartitles))
            title(vartitles(ii),'FontSize',24);
            if      strcmp(vartitles(ii),'Vorticity') || ...
                    strcmp(vartitles(ii),'Divergence') || ...
                    strcmp(vartitles(ii),'Convection') || ...
                    strcmp(vartitles(ii),'Compression') || ...
                    strcmp(vartitles(ii),'Evolution') || ...
                    strcmp(vartitles(ii),'Baroclinic') || ...
                    strcmp(vartitles(ii),'Baroclinic check') || ...
                    strcmp(vartitles(ii),'Viscous') || ...
                    strcmp(vartitles(ii),'Div(u)') || ...
                    strcmp(vartitles(ii),'S11') || ...
                    strcmp(vartitles(ii),'S12') || ...
                    strcmp(vartitles(ii),'S22') || ...
                    strcmp(vartitles(ii),'\Omega Baroclinic') || ...
                    strcmp(vartitles(ii),'S')
                
                vorticitymap
                valus=get(gca,'clim');
                set(gca,'clim',[-max(abs(valus)) max(abs(valus))])
                freezeColors
                cvals=get(gca,'clim');
                Lc=cvals(2)-cvals(1);
                del=10^(floor(log10(Lc))-1);
                %clo=(ceil(cvals(1)/del)+5)*del;
                %chi=(floor(cvals(2)/del)-5)*del;
                clo=(ceil ((cvals(1)+Lc/8)/del))*del;
                chi=(floor((cvals(2)-Lc/8)/del))*del;
                cmd=round((cvals(1)+cvals(2))/2/del)*del;
                if colorbarloc~=0
                    cbh=colorbar(colorbarloc,'XTick',[clo cmd chi],'FontSize',16);
                    %set(cbh,'Position',get(cbh,'Position')-[0 0.0 0 0])
                    %cbfreeze(cbh)
                end
            elseif strcmp(vartitles(ii),'Mass Fraction') || strcmp(vartitles(ii),'Mole Fraction') 
                speciesmap
                set(gca,'clim',[delp 1-delp])
                freezeColors
                cvals=get(gca,'clim');
                Lc=cvals(2)-cvals(1);
                del=10^(floor(log10(Lc))-1);
                clo=(ceil ((cvals(1)+Lc/8)/del))*del;
                chi=(floor((cvals(2)-Lc/8)/del))*del;
                cmd=round((cvals(1)+cvals(2))/2/del)*del;
                if colorbarloc~=0
                    cbh=colorbar(colorbarloc,'XTick',[clo cmd chi],'FontSize',16);
                    %set(cbh,'Position',get(cbh,'Position')-[0 0.0 0 0])
                    %cbfreeze(cbh)
                end
            elseif  strcmp(vartitles(ii),'Density') || ...
                    strcmp(vartitles(ii),'Enstrophy (\Omega)') || ...
                    strcmp(vartitles(ii),'KE_{irr}/KE_{sum}') || ...
                    strcmp(vartitles(ii),'KE_{sol}/KE_{sum}') || ...
                    strcmp(vartitles(ii),'KE_{irr}') || ...
                    strcmp(vartitles(ii),'KE_{tot}') || ...
                    strcmp(vartitles(ii),'KE_{mean}') || ...
                    strcmp(vartitles(ii),'KE_{sol}') || ...
                    strcmp(vartitles(ii),'KE') || ...
                    strcmp(vartitles(ii),'P/\') || ...
                    strcmp(vartitles(ii),'log(\rho)') || ...
                    strcmp(vartitles(ii),'log(P)') || ...
                    strcmp(vartitles(ii),'Temperature')
                densitymap
                valus=get(gca,'clim');
                set(gca,'clim',[-max(abs(valus)) max(abs(valus))])
                freezeColors
                cvals=get(gca,'clim');
                Lc=cvals(2)-cvals(1);
                del=10^(floor(log10(Lc))-1);
                clo=(ceil ((cvals(1)+Lc/8)/del))*del;
                chi=(floor((cvals(2)-Lc/8)/del))*del;
                cmd=round((cvals(1)+cvals(2))/2/del)*del;
                if colorbarloc~=0
                    cbh=colorbar(colorbarloc,'XTick',[clo cmd chi],'FontSize',16);
                    %set(cbh,'Position',get(cbh,'Position')-[0 0.0 0 0])
                    %cbfreeze(cbh)
                end
            elseif      strcmp(vartitles(ii),'u_{irr}') || ...
                        strcmp(vartitles(ii),'v_{irr}') || ...
                        strcmp(vartitles(ii),'u_{sol}') || ...
                        strcmp(vartitles(ii),'v_{sol}') || ...
                        strcmp(vartitles(ii),'u_{mean}') || ...
                        strcmp(vartitles(ii),'v_{mean}') || ...
                        strcmp(vartitles(ii),'u_{tot}') || ...
                        strcmp(vartitles(ii),'v_{tot}') || ...
                        strcmp(vartitles(ii),'Div_{irr}') || ...
                        strcmp(vartitles(ii),'Vort_{irr}') || ...
                        strcmp(vartitles(ii),'Div_{sol}') || ...
                        strcmp(vartitles(ii),'Vort_{sol}') || ...
                        strcmp(vartitles(ii),'Div_{mean}') || ...
                        strcmp(vartitles(ii),'Vort_{mean}') || ...
                        strcmp(vartitles(ii),'Div_{tot}') || ...
                        strcmp(vartitles(ii),'Vort_{tot}') || ...
                        strcmp(vartitles(ii),'D\Omega/Dt') || ...
                        strcmp(vartitles(ii),'d\Omega/dt') || ...
                        strcmp(vartitles(ii),'\Omega Convection') || ...
                        strcmp(vartitles(ii),'\Omega Compression') || ...
                        ... %strcmp(vartitles(ii),'\Omega Baroclinic') || ...
                        strcmp(vartitles(ii),'\Omega Viscous')  
                    
                    cvals=get(gca,'clim');
                    set(gca,'clim',[-max(abs(cvals)) max(abs(cvals))])
                    densitymap

                %colormap('jet')
                freezeColors
                cvals=get(gca,'clim');
                Lc=cvals(2)-cvals(1);
                del=10^(floor(log10(Lc))-1);
                clo=(ceil ((cvals(1)+Lc/8)/del))*del;
                chi=(floor((cvals(2)-Lc/8)/del))*del;
                cmd=round((cvals(1)+cvals(2))/2/del)*del;
                if colorbarloc~=0
                    cbh=colorbar(colorbarloc,'XTick',[clo cmd chi],'FontSize',16);
                    %set(cbh,'Position',get(cbh,'Position')-[0 0.0 0 0])
                    %cbfreeze(cbh)
                end
            else
                colormap('jet')
                freezeColors
                cvals=get(gca,'clim');
                Lc=cvals(2)-cvals(1);
                del=10^(floor(log10(Lc))-1);
                clo=(ceil ((cvals(1)+Lc/8)/del))*del;
                chi=(floor((cvals(2)-Lc/8)/del))*del;
                cmd=round((cvals(1)+cvals(2))/2/del)*del;
                if colorbarloc~=0
                    cbh=colorbar(colorbarloc,'XTick',[clo cmd chi],'FontSize',16);
                    %set(cbh,'Position',get(cbh,'Position')-[0 0.0 0 0])
                    %cbfreeze(cbh)
                end
            end
        end
        if sum(Xcont)>0
            if Xcont(ii)==1
                hold on
                mycs=get(gca,'clim');
                showXcont_gen(xs, ys, u_var_X, mycs(2))
                hold off
            end
        end
        if sum(dovec==ii)>0
            hold on
            [cvals]=get(gca,'clim');
            showvec_gen(xs,ys,u_vec,v_vec,cvals(1),cvals(2),0)
            hold off
        end
        if strcmp(el_myplot,'veldecomp') && ii<4
            hold on
            [cvals]=get(gca,'clim');
            showvec_gen(xs,ys,u_vec(:,:,2*ii-1),u_vec(:,:,2*ii),cvals(1),cvals(2),0)
            hold off
        end   
        if strcmp(el_myplot,'baroterms') && ii<4 %(abs(ii-2.5)<1)
            hold on
            [cvals]=get(gca,'clim');
            showvec_gen(xs,ys,u_vec(:,:,2*ii-1),u_vec(:,:,2*ii),cvals(1),cvals(2),0)
            %showvec_gen(xs,ys,u_vec(:,:,2*ii-3),u_vec(:,:,2*ii-2),cvals(1),cvals(2),0)
            hold off
        end    
        if strcmp(el_myplot,'velstuff') && ii<4 %(abs(ii-2.5)<1)
            hold on
            [cvals]=get(gca,'clim');
            showvec_gen(xs,ys,u_vec(:,:,2*ii-1),u_vec(:,:,2*ii),cvals(1),cvals(2),0)
            %showvec_gen(xs,ys,u_vec(:,:,2*ii-3),u_vec(:,:,2*ii-2),cvals(1),cvals(2),0)
            hold off
        end         
        if strcmp(el_myplot,'velstuff') && ii>=4 %(abs(ii-2.5)<1)
            hold on
            [cvals]=get(gca,'clim');
            showvec_gen(xs,ys,u_vec(:,:,7),u_vec(:,:,8),cvals(1),cvals(2),0)
            %showvec_gen(xs,ys,u_vec(:,:,2*ii-3),u_vec(:,:,2*ii-2),cvals(1),cvals(2),0)
            hold off
        end        
        makepretty
    end
    if addvec==1
        %subplot(subx,suby,numplots+1)
        whichsubplot(nrp,nop,deltasub,stackhorz,0,numplots+1)
        cmax=1;
        cmin=0;
        showvec_gen(xs,ys,u_vec,v_vec,cmin,cmax,1)
        makepretty
    end
    
    if docoef==1
        %subplot(subx,suby,numplots+addvec+docoef)
        whichsubplot(nrp,nop,deltasub,stackhorz,0,numplots+addvec+docoef)
        showcoef_gen(el_jcs,el_spm,el_filebase,el_station_num,char(el_myplot_comps(1)))
        if not(isempty(vartitles))
            title('Coefficients','FontSize',24);
        end
        makepretty
    end
    
    if dodom==1
        %subplot(subx,suby,numplots+addvec+docoef+dodom)
        whichsubplot(nrp,nop,deltasub,stackhorz,0,numplots+addvec+docoef+dodom)
        if plotdom==1
            showdom_gen(el_jcs,el_spm,el_filebase,el_station_num)
        else
            showcoef_gen(el_jcs,el_spm,el_filebase,el_station_num,'DOMAINFORMATLAB')
        end
        if not(isempty(vartitles))
            title('Domain Decomposition','FontSize',24);
        end
        makepretty
    end
    
    if dodom==2
        %subplot(subx,suby,numplots+addvec+docoef+1)
        whichsubplot(nrp,nop,deltasub,stackhorz,0,numplots+addvec+docoef+1)
        showcoef_gen(el_jcs,el_spm,el_filebase,el_station_num,'DOMAINFORMATLAB')
        if not(isempty(vartitles))
            title('Domain Decomposition','FontSize',24);
        end
        makepretty
        %subplot(subx,suby,numplots+addvec+docoef+2)
        whichsubplot(nrp,nop,deltasub,stackhorz,0,numplots+addvec+docoef+2)
        showdom_gen(el_jcs,el_spm,el_filebase,el_station_num)
        if not(isempty(vartitles))
            title('Domain Decomposition','FontSize',24);
        end
        makepretty
    end
    
    if dogrid==1
        hold all
        %subplot(subx,suby,numplots+addvec+docoef+dodom+dogrid)
        whichsubplot(nrp,nop,deltasub,stackhorz,0,numplots+addvec+docoef+dodom+dogrid)
        showgrid_gen(el_jcs,el_watchit,el_spm,el_filebase,el_station_num,el_gen_var)
        if not(isempty(vartitles))
            title('Grid','FontSize',24);%,'Interpreter','latex');
        end
        makepretty
    end
    
    if dostat==1
        %subplot(subx,suby,iii)
        whichsubplot(nrp,nop,deltasub,stackhorz,stackhorz,numplots+addvec+docoef+dodom+dogrid+dostat)
        [timeout, varsout, breaks] = showme_statread(el_filebase,2,5,4,22,time);
        bi=1; %variable number to plot
        plot(timeout(breaks(bi):breaks(bi+1)-1),varsout(breaks(bi):breaks(bi+1)-1))
        set(gca,'FontSize',16)
        %outerpos = get(gca,'Position');
        %set(gca,'Position',outerpos+axesshift)
        makepretty
    end
    
    if numlineplots>0
        for ii=1:abs(numlineplots)
            %subplot(subx,suby,ii)
            whichsubplot(nrp,nop,deltasub,stackhorz,stackhorz,numplots+addvec+docoef+dodom+dogrid+dostat+ii)
            xls=xs;
            yls=ys;
            uls=u_var_use(:,:,lineplots(ii));
            for ijk=1:loopx
                xls=xls(1:(end+1)/2);
                uls=uls(:,1:(end+1)/2);
            end
            for ijk=1:loopy
                yls=ys(1:(end+1)/2);
                uls=uls(1:(end+1)/2,:);
            end
            plotxlines(xls,yls,uls,abs(numxlines),ii==1);
            if not(isempty(vartitles))
                title(['Vertical Lines of ',char(vartitles(lineplots(ii)))],'FontSize',24);
            end
            if varmaxes(lineplots(ii))>varmines(lineplots(ii))
                %set(gca,'ylim',[varmines(lineplots(ii)) varmaxes(lineplots(ii))])
            end
            makepretty
        end
    elseif numlineplots<0 %make it negative to do ylines
        for ii=1:abs(numlineplots)
            %subplot(subx,suby,ii)
            whichsubplot(nrp,nop,deltasub,stackhorz,stackhorz,numplots+addvec+docoef+dodom+dogrid+dostat+ii)
            xls=xs;
            yls=ys;
            uls=u_var_use(:,:,lineplots(ii));
            for ijk=1:loopx
                xls=xls(1:(end+1)/2);
                uls=uls(:,1:(end+1)/2);
            end
            for ijk=1:loopy
                yls=ys(1:(end+1)/2);
                uls=uls(1:(end+1)/2,:);
            end
            plotylines(xls,yls,uls,abs(numylines),ii==1);
            if not(isempty(vartitles))
                title(['Vertical Lines of ',vartitles(lineplots(ii))],'FontSize',24);
            end
            makepretty
        end
    end
    
    for bgi=1:dobgdens
        whichsubplot(nrp,nop,deltasub,stackhorz,1==0,numplots+addvec+docoef+dodom+dogrid+dostat+abs(numlineplots)+bgi)
        xls=xs;
        yls=ys;
        if bgi==1
            uls=u_vars(:,:,1);
        elseif bgi==2
            uls=u_vars(:,:,end-1);
        else
            uls=u_vars(:,:,end);
        end
        for ijk=1:loopx
            xls=xls(1:(end+1)/2);
            uls=uls(:,1:(end+1)/2);
        end
        for ijk=1:loopy
            yls=ys(1:(end+1)/2);
            uls=uls(1:(end+1)/2,:);
        end
        if bgi==2
            for thisi=1:length(xls)
                uls(:,thisi) = uls(:,thisi) - ( (1+sign(yls))/2*(1/Ma^2).*exp(-Ma^2*(1+oAt)*yls) + (1-sign(yls))/2*(1/Ma^2).*exp(-Ma^2*(1-oAt)*yls) );
            end
        elseif bgi==3
            uls = uls - (1/Ma^2);
        end
        plotdenslines(xls,yls,uls,denslines,bgi==dobgdens,bgi);
        set(gca,'YTickLabel',[])
        ubuff=max(0.25*(max(uls(:))-min(uls(:))),1e-6);
        if not(isempty(vartitles))
            if bgi==1
                title('Density','FontSize',24);
                %title('Density Profiles','FontSize',24);
                %set(gca,'xlim',[min(0.8,min(uls(:))-ubuff) max(1.2,max(uls(:))+ubuff)])
                set(gca,'xlim',[min(uls(:))-ubuff max(uls(:))+ubuff])
                display(['Spike At = ', num2str(botAtl), ' or ', num2str(botAth)])
                display(['Bubble At = ', num2str(topAtl), ' or ', num2str(topAth)])
            elseif bgi==2
                %title('Pressure Profiles','FontSize',24);
                title('Pressure','FontSize',24);
                %set(gca,'xlim',[min(97 ,min(uls(:))-ubuff) max(103,max(uls(:))+ubuff)])
                set(gca,'xlim',[min(uls(:))-ubuff max(uls(:))+ubuff])
            else
                %title('Temperature Profiles','FontSize',24);
                title('Temperature','FontSize',24);
                %set(gca,'xlim',[min(99 ,min(uls(:))-ubuff) max(101,max(uls(:))+ubuff)])
                set(gca,'xlim',[min(uls(:))-ubuff max(uls(:))+ubuff])
            end
        end
        makepretty
    end
    
    
    if el_saveit==1
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat(savefld,el_filebase,'_',savestr,'_',num2str(el_station_num));
        display(['Saving with filebase: ', curstr])
        %    curstr=strcat('plots/',el_filebase,'_',savestr,'_',num2str(el_station_num),'.fig');
        %    saveas(gcf,curstr)
        %    curstr=[curstr, '.png' ];
        %    saveas(gcf,curstr)
        %    print('-dpng','-zbuffer','-r300',curstr)
        %    print('-dpng','-zbuffer',curstr)
        %print('-dpng',[curstr,'.png'])
        
        % print ('-dpng','-r72', [curstr, '.p.png' ])
        % print ('-depsc2', [curstr, '.eps' ])
        
        %  saveas(gcf,[curstr,'.fig'])
        
        
        
         % savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png', '-r120') %use this if doing from mac
        %savefig_e(curstr, 'png')%, '-r120') %use this if doing on sporti
        %savefig_e([curstr, 'hi'], 'png')%, '-r300') %use this if doing on sporti
        savefig(curstr)
        % print ('-depsc2', [curstr, '.eps' ])
        
    end
end

if avexline==1
    if stackhorz==1 && 1==0
        subx=1;
        suby=numplots;
    else
        subx=ceil(numplots/linesuby);
        suby=linesuby;
    end
    if el_cleanup==1 && forceno2Dplots==0 && el_saveit==1
        figure('Visible','off','Position',[0 0  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        %figure('Visible','off','Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    else
        if forceno2Dplots==0
            figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        end
    end
    for ii=1:numplots
        subplot(subx,suby,ii)
        aveu=sum(u_var_use(:,:,ii),2)./length(u_var_use(1,:,ii));
        plot(ys,aveu,'k','LineWidth',2)
        if showXlevs==1
            curylims=get(gca,'ylim');
            hold on
            ypts=[min(aveu(:))-(max(aveu(:))-min(aveu(:))) max(aveu(:))+(max(aveu(:))-min(aveu(:)))];
            plot([Xbtop Xbtop],ypts,'--','Color',[60 135 190]/255)
            plot([Xbmid Xbmid],ypts, ':','Color',[60 135 190]/255)
            plot([Xbbot Xbbot],ypts,'--','Color',[60 135 190]/255)
            plot([Xstop Xstop],ypts,'--','Color',[164 40 40]/255)
            plot([Xsmid Xsmid],ypts, ':','Color',[164 40 40]/255)
            plot([Xsbot Xsbot],ypts,'--','Color',[164 40 40]/255)            
            hold off
            set(gca,'ylim',curylims)
        end
        if not(isempty(vartitles))
            title(vartitles(ii),'FontSize',24);
        end
        set(gca,'FontSize',16)
        set(gca,'xlim',[min(ys) max(ys)])
        makepretty
    end
    if el_saveit==1
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat(savefld,el_filebase,'_',savestr,'_avexlines_',num2str(el_station_num));
        %    curstr=strcat('plots/',el_filebase,'_',savestr,'_',num2str(el_station_num),'.fig');
        %    saveas(gcf,curstr)
        %    curstr=[curstr, '.png' ];
        %    saveas(gcf,curstr)
        %    print('-dpng','-zbuffer','-r300',curstr)
        %    print('-dpng','-zbuffer',curstr)
        %    print('-dpng',curstr)
        %print('-dpng',[curstr,'.png'],'-r120')
        %print ('-depsc2', [curstr, '.eps' ])
        %savefig_e(curstr, 'png', '-r72')
        %print ('-dpng', [curstr, '.png' ])
        %savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png')%, '-r240') %use this if doing from mac
        savefig(curstr)
          %savefig_e(curstr, 'png', '-r120') %use this if doing on sporti
        %  saveas(gcf,[curstr,'.fig'])
        %savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png', '-r120')
    end
    
end

if aveyline==1
    if stackhorz==1 && 1==0
        subx=1;
        suby=numplots;
    else
        subx=ceil(numplots/linesuby);
        suby=linesuby;
    end
    if el_cleanup==1 && forceno2Dplots==0 && el_saveit==1
        figure('Visible','off','Position',[0 0  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        %figure('Visible','off','Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    else
        if forceno2Dplots==0
            figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        end
    end
    for ii=1:numplots
        subplot(subx,suby,ii)
        aveu=sum(u_var_use(:,:,ii),1)./length(u_var_use(:,1,ii));
        plot(xs,aveu,'k','LineWidth',2)
        if showXlevs==1
            curylims=get(gca,'ylim');
            hold on
            ypts=[min(aveu(:))-(max(aveu(:))-min(aveu(:))) max(aveu(:))+(max(aveu(:))-min(aveu(:)))];
            plot([Xbtop Xbtop],ypts,'--','Color',[60 135 190]/255)
            plot([Xbmid Xbmid],ypts, ':','Color',[60 135 190]/255)
            plot([Xbbot Xbbot],ypts,'--','Color',[60 135 190]/255)
            plot([Xstop Xstop],ypts,'--','Color',[164 40 40]/255)
            plot([Xsmid Xsmid],ypts, ':','Color',[164 40 40]/255)
            plot([Xsbot Xsbot],ypts,'--','Color',[164 40 40]/255)            
            hold off
            set(gca,'ylim',curylims)
        end
        if not(isempty(vartitles))
            title(vartitles(ii),'FontSize',24);
        end
        set(gca,'FontSize',16)
        set(gca,'xlim',[min(xs) max(xs)])
        makepretty
    end
    if el_saveit==1
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat(savefld,el_filebase,'_',savestr,'_aveylines_',num2str(el_station_num));
        %    curstr=strcat('plots/',el_filebase,'_',savestr,'_',num2str(el_station_num),'.fig');
        %    saveas(gcf,curstr)
        %    curstr=[curstr, '.png' ];
        %    saveas(gcf,curstr)
        %    print('-dpng','-zbuffer','-r300',curstr)
        %    print('-dpng','-zbuffer',curstr)
        %    print('-dpng',curstr)
        %print('-dpng',[curstr,'.png'],'-r120')
        %print ('-depsc2', [curstr, '.eps' ])
        %savefig_e(curstr, 'png', '-r72')
        %print ('-dpng', [curstr, '.png' ])
         %       savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png')%, '-r240') %use this if doing from mac
        savefig(curstr)
        %  savefig_e(curstr, 'png', '-r120') %use this if doing on sporti
        %  saveas(gcf,[curstr,'.fig'])
        %savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png', '-r120')
    end
    
end


if numxlines>0
    if stackhorz==1 && 1==0
        subx=1;
        suby=numplots;
    else
        subx=ceil(numplots/linesuby);
        suby=linesuby;
    end
    if el_cleanup==1 && forceno2Dplots==0 && el_saveit==1
        figure('Visible','off','Position',[0 0  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        %figure('Visible','off','Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    else
        if forceno2Dplots==0
            figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        end
    end    
    for ii=1:numplots
        subplot(subx,suby,ii)
        xls=xs;
        yls=ys;
        uls=u_var_use(:,:,ii);
        for ijk=1:loopx
            xls=xls(1:(end+1)/2);
            uls=uls(:,1:(end+1)/2);
        end
        for ijk=1:loopy
            yls=ys(1:(end+1)/2);
            uls=uls(1:(end+1)/2,:);
        end
        plotxlines(xls,yls,uls,numxlines,ii==numplots);
        if bgstuff==1
            if ii==11
                setylimsat = get(gca,'ylim');
                hold on
                plot(yls,( (1+sign(yls))/2.*exp(-Ma^2*(1+oAt)*yls) + (1-sign(yls))/2.*exp(-Ma^2*(1-oAt)*yls) )/Ma^2,'k--','LineWidth',1)
                plot(yls,( (1-sign(yls))/2.*exp(-Ma^2*(1+oAt)*yls) + (1+sign(yls))/2.*exp(-Ma^2*(1-oAt)*yls) )/Ma^2,'b--','LineWidth',1)
                hold off
                set(gca,'ylim',setylimsat);
            end
            if ii==10
                setylimsat = get(gca,'ylim');
                hold on
                plot(yls,( (1+sign(yls))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yls) + (1-sign(yls))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yls) ),'k--','LineWidth',1)
                plot(yls,( (1-sign(yls))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yls) + (1+sign(yls))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yls) ),'b--','LineWidth',1)
                hold off
                set(gca,'ylim',setylimsat);
            end
        end
        if showXlevs==1
            curylims=get(gca,'ylim');
            hold on
            ypts=[min(uls(:))-(max(uls(:))-min(uls(:))) max(uls(:))+(max(uls(:))-min(uls(:)))];
            plot([Xbtop Xbtop],ypts,'--','Color',[60 135 190]/255)
            plot([Xbmid Xbmid],ypts, ':','Color',[60 135 190]/255)
            plot([Xbbot Xbbot],ypts,'--','Color',[60 135 190]/255)
            plot([Xstop Xstop],ypts,'--','Color',[164 40 40]/255)
            plot([Xsmid Xsmid],ypts, ':','Color',[164 40 40]/255)
            plot([Xsbot Xsbot],ypts,'--','Color',[164 40 40]/255)
            hold off
            set(gca,'ylim',curylims)
        end
        if not(isempty(vartitles))
            title(vartitles(ii),'FontSize',24);
        end
        set(gca,'FontSize',16)
        makepretty
    end
    if strcmp(el_myplot,'rho')
        display(['Spike At = ', num2str(botAtl), ' or ', num2str(botAth)])
        display(['Bubble At = ', num2str(topAtl), ' or ', num2str(topAth)])
    end
    if el_saveit==1
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat(savefld,el_filebase,'_',savestr,'_xlines_',num2str(el_station_num));
        %    curstr=strcat('plots/',el_filebase,'_',savestr,'_',num2str(el_station_num),'.fig');
        %    saveas(gcf,curstr)
        %    curstr=[curstr, '.png' ];
        %    saveas(gcf,curstr)
        %    print('-dpng','-zbuffer','-r300',curstr)
        %    print('-dpng','-zbuffer',curstr)
        %    print('-dpng',curstr)
        %print('-dpng',[curstr,'.png'],'-r120')
        %print ('-depsc2', [curstr, '.eps' ])
        %savefig_e(curstr, 'png', '-r72')
        %print ('-dpng', [curstr, '.png' ])
         %       savefig(curstr, 'eps')
        %savefig_e(curstr, 'png')%, '-r240') %use this if doing from mac
        savefig(curstr)
        %  savefig_e(curstr, 'png', '-r120') %use this if doing on sporti
        %  saveas(gcf,[curstr,'.fig'])
        %savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png', '-r120')
    end
    
end

if numylines>0
    if stackhorz==1 && 1==0
        subx=1;
        suby=numplots;
    else
        subx=ceil(numplots/linesuby);
        suby=linesuby;
    end
    if el_cleanup==1 && forceno2Dplots==0 && el_saveit==1
        figure('Visible','off','Position',[0 0  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        %figure('Visible','off','Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
    else
        if forceno2Dplots==0
            figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        end
    end      
    for ii=1:numplots
        subplot(subx,suby,ii)
        xls=xs;
        yls=ys;
        uls=u_var_use(:,:,ii);
        for ijk=1:loopx
            xls=xls(1:(end+1)/2);
            uls=uls(:,1:(end+1)/2);
        end
        for ijk=1:loopy
            yls=ys(1:(end+1)/2);
            uls=uls(1:(end+1)/2,:);
        end
        plotylines(xls,yls,uls,numylines,ii==numplots);
        if showXlevs==1
            curylims=get(gca,'ylim');
            hold on
            ypts=[min(uls(:))-(max(uls(:))-min(uls(:))) max(uls(:))+(max(uls(:))-min(uls(:)))];
            plot([Xbtop Xbtop],ypts,'--','Color',[60 135 190]/255)
            plot([Xbmid Xbmid],ypts, ':','Color',[60 135 190]/255)
            plot([Xbbot Xbbot],ypts,'--','Color',[60 135 190]/255)
            plot([Xstop Xstop],ypts,'--','Color',[164 40 40]/255)
            plot([Xsmid Xsmid],ypts, ':','Color',[164 40 40]/255)
            plot([Xsbot Xsbot],ypts,'--','Color',[164 40 40]/255)            
            hold off
            set(gca,'ylim',curylims)
        end
        if not(isempty(vartitles))
            title(vartitles(ii),'FontSize',24);
        end
        set(gca,'FontSize',16)
        makepretty
    end
    
    if el_saveit==1
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat(savefld,el_filebase,'_',savestr,'_ylines_',num2str(el_station_num));
        %    curstr=strcat('plots/',el_filebase,'_',savestr,'_',num2str(el_station_num),'.fig');
        %    saveas(gcf,curstr)
        %    curstr=[curstr, '.png' ];
        %    saveas(gcf,curstr)
        %    print('-dpng','-zbuffer','-r300',curstr)
        %    print('-dpng','-zbuffer',curstr)
        %    print('-dpng',curstr)
        
        %print ('-depsc2', [curstr, '.eps' ])
        %        savefig_e(curstr, 'eps')
        %savefig(curstr, 'png')%, '-r240') %use this if doing from mac
        savefig(curstr)
        %  savefig_e(curstr, 'png', '-r120') %use this if doing on sporti
        %  saveas(gcf,[curstr,'.fig'])
        %savefig_e(curstr, 'eps')
        %savefig_e(curstr, 'png', '-r120')
        %savefig_e(curstr, 'png', '-r72')
        
    end
end

for ii=1:numplots
    display(['max for variable ',num2str(ii),' =' ,num2str(max(max(u_var_use(:,:,ii))))])
    display(['min for variable ',num2str(ii),' = ',num2str(min(min(u_var_use(:,:,ii))))])
end

%___________________________________________________________________________________________
%___________________________________________________________________________________________


    function whichsubplot(numregplots,numoppplots,delsub,dohorz,forceopp,subiter)
        if dohorz==1
            vertn=numregplots;
            horzn=numoppplots;
            mysubx=horzn*horzh+verth+space;
            mysuby=vertn;
            if forceopp==1
                subvals=((verth+space)*vertn+subiter-vertn)+(1:horzh*vertn) - 1;
            else
                subvals=subiter:vertn:vertn*verth;
            end
            %mysuby=numregplots;
            %mysubx=delsub;
            %if forceopp==1
            %    subvals = ((delsub-numoppplots + subiter-numregplots-1)*numregplots+1)+subbuff:((delsub-numoppplots + subiter - numregplots )*numregplots)-subbuff;
            %else
            %    subvals = subiter:numregplots:(delsub-numoppplots)*numregplots;
            %end
        else
            mysubx=numregplots;
            mysuby=delsub;
            if forceopp==1
                subvals = subiter+subbuff*delsub:delsub:delsub*numregplots-subbuff*delsub;
            else
                subvals = (subiter-1)*delsub+1:(subiter-1)*delsub+numregplots;
            end
        end
        subplot(mysubx,mysuby,subvals)
    end

    function [list_out] = varlist(listname)
        if strcmp(listname,'rho')
            list_out={'Density_rho'};
            vartitles ={'Density'};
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
        elseif strcmp(listname,'Y') || strcmp(listname, 'dYdx')
            list_out={'Density_rho', 'Species_Scalar_1'};
            scalarnum = 0;
            vartitles ={'Mass Fraction'};
        elseif strcmp(listname,'X')
            list_out={'Density_rho', 'Species_Scalar_1'};
            scalarnum = 0;
            %   dobgdens=1;
            densmax=2.0;
            densmin=0.0;
            vartitles ={'Mole Fraction'};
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
        elseif strcmp(listname,'RTP')
            list_out={'Density_rho', 'Temperature','Pressure'};
            %vartitles={'Density', 'Temperature','Pressure'}
            scalarnum = 0;
        elseif strcmp(listname,'adaptvars')
            list_out={'Temperature', 'X_Velocity','Y_Velocity','Mass_Frac_1','MagVort','NormS','GradY_1'};
            vartitles={'Temperature', 'X Velocity','Y Velocity','Mass Frac','MagVort','NormS','GradY'};
            scalarnum = 0;
        elseif strcmp(listname,'allrhovars')
            list_out={'Density_rho', 'X_Momentum','Y_Momentum','E_Total','Species_Scalar_1','Pressure'};
            scalarnum = 0;
        elseif strcmp(listname,'allvars')
            list_out={'Density_rho', 'X_Momentum','Y_Momentum','E_Total','Species_Scalar_1','Pressure'};
            scalarnum = 0;
        elseif strcmp(listname,'myvort') || strcmp(listname,'myvortn')
            list_out={'Density_rho','X_Momentum','Y_Momentum'};
            scalarnum = 0;
            vartitles ={'Vorticity'};
        elseif strcmp(listname,'veldecomp') 
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            Xcont = [1:20]./[1:20];
            scalarnum = 0;
            linesuby=2;
            vartitles ={'KE_{irr}', 'KE_{sol}' ,'KE_{tot}', 'KE_{sol}/KE_{sum}'};
            showXlevs=1;
        elseif strcmp(listname,'veldecompcheck')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            Xcont = [1:20]./[1:20];
            scalarnum = 0;
            vartitles ={'u_{irr}', 'v_{irr}', 'u_{sol}', 'v_{sol}', 'u_{mean}', 'v_{mean}', 'u_{tot}', 'v_{tot}',...
                'Div_{irr}', 'Vort_{irr}', 'Div_{sol}', 'Vort_{sol}','Div_{mean}', 'Vort_{mean}','Div_{tot}', 'Vort_{tot}'};
            linesuby=8;
            suby2D=8;
            showXlevs=1;            
        elseif strcmp(listname,'uvdP')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure','Temperature'};
            Xcont = [1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1];
            scalarnum = 0;
            linesuby=4;
        elseif strcmp(listname,'uv')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            Xcont = [1 1 1 1 1];
            scalarnum = 0;
       elseif strcmp(listname,'velstuff')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure'};
            scalarnum = 0;
            Xcont = [0 0 0 1 1 1 ];
            vartitles ={'Mole Fraction', 'Mole Fraction', 'Mole Fraction', 'KE', 'Divergence', 'Vorticity'};
            linesuby=3;
            suby2D=3;
        elseif strcmp(listname,'vortterms')%Pressure
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure'};
            scalarnum = 0;
            vectornum = [0 0];
            dovec = [1];
            Xcont = [0 1 1 1 1 1 ];
            vartitles ={'Mole Fraction', 'Vorticity', 'Evolution', 'Compression', 'Baroclinic', 'Viscous'};
            linesuby=3;
        elseif strcmp(listname,'baroterms')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure'};
            scalarnum = 0;
            %vectornum = [0 0];
            %dovec = [1];
            Xcont = [1:20]./[1:20];
            showXlevs=1;
            suby2D=3;
            vartitles ={'P/\rho', 'log(\rho)','log(P)','Baroclinic', 'Vorticity', '\Omega Baroclinic', 'Baroclinic check'};
                %'d\Omega/dt', '\Omega Convection', ...
                %,'\Omega Compressibility', '\Omega Baroclinic', '\Omega Viscous'};
        elseif strcmp(listname,'enstterms')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure'};
            scalarnum = 0;
            %vectornum = [0 0];
            %dovec = [1];
            Xcont = [1:20]./[1:20];
            showXlevs=1;
            vartitles ={'Enstrophy (\Omega)', 'd\Omega/dt','\Omega Convection','\Omega Compression', '\Omega Baroclinic', '\Omega Viscous'};
                %'d\Omega/dt', '\Omega Convection', ...
                %,'\Omega Compressibility', '\Omega Baroclinic', '\Omega Viscous'};
        elseif strcmp(listname,'Ymyvortn')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            vectornum = [0 0];
        elseif strcmp(listname,'XVTG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Temperature'};
            scalarnum = 0;
            dogrid = 1;
            vartitles ={'Mole Fraction','Vorticity','Temperature','Grid'};
            Xcont = [0 0 0 0 0];
            %varmaxes = [1 30 10];%[1  30  0.665];
            %varmines = [1 -30 -10];%[0 -30  0.275];
        elseif strcmp(listname,'XVdivuG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
            vartitles ={'Mole Fraction','Vorticity','Div(u)','Grid'};
            Xcont = [0 0 0 0 0];
        elseif strcmp(listname,'XrhoVG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
            vartitles ={'Mole Fraction', 'Density','Vorticity','Grid'};
            Xcont = [0 0 0 0 0];
            varmaxes = [1 1.5  10 ];
            varmines = [0 0.5 -10 ];
        elseif strcmp(listname,'XV')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            Xcont = [0 0 0 0];
            dobgdens=1;
            vartitles ={'Mole Fraction', 'Vorticity'};
        elseif strcmp(listname,'myXV')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure','Temperature'};
            scalarnum = 0;
            Xcont = [0 1 0 0 0 0 0 0 0];
            dobgdens=3;
            vectornum = [0 0];
            dovec = 1;
            vartitles ={'Mole Fraction', 'Vorticity'};
        elseif strcmp(listname,'XVG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
            Xcont = [0 1 0 0];
            vartitles ={'Mole Fraction', 'Vorticity','Grid'};
        elseif strcmp(listname,'rhoXVG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
            lineplots=2;
            numlineplots = 1;
            vartitles ={'Mole Fraction', 'Density', 'Vorticity','Grid'};
        elseif strcmp(listname,'myYVG')
            list_out={'Mass_Frac_1','MagVort'};
            scalarnum = 0;
            dogrid = 1;
        elseif strcmp(listname,'rhoYVG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
            lineplots=2;
            numlineplots = 1;
            vartitles ={'Mass Fraction', 'Density', 'Vorticity','Grid'};
        elseif strcmp(listname,'YV')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            vartitles ={'Mass Fraction', 'Vorticity'};
        elseif strcmp(listname,'YVG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;
            vartitles ={'Mass Fraction', 'Vorticity','Grid'};
        elseif strcmp(listname,'YVPG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Pressure'};
            scalarnum = 0;
            dogrid = 1;
            lineplots=3;
            numlineplots = 1;
            vartitles ={'Mass Fraction', 'Vorticity','Pressure Variation','Grid'};
            getglobvar=1;
        elseif strcmp(listname,'YVTG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Temperature'};
            scalarnum = 0;
            dogrid = 1;
            lineplots=3;
            numlineplots = 1;
            vartitles ={'Mass Fraction', 'Vorticity','Temperature','Grid'};
        elseif strcmp(listname,'YVuG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            dogrid = 1;Pressure
            lineplots=3;
            numlineplots = 1;
            vartitles ={'Mass Fraction', 'Vorticity','Vertical Velocity','Grid'};
        elseif strcmp(listname,'YVuTG')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1','Temperature'};
            scalarnum = 0;
            dogrid = 1;
            lineplots=[3 4];
            numlineplots = 2;
            vartitles ={'Mass Fraction', 'Vorticity','Vertical Velocity','Temperature','Grid'};
        elseif strcmp(listname,'rhovelvec')
            list_out={'Density_rho','X_Momentum','Y_Momentum'};
            scalarnum = 1;
            vectornum = [0 0];
        elseif strcmp(listname,'strain')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Species_Scalar_1'};
            scalarnum = 0;
            %vectornum = [0 0];
            %dovec = 1;
            Xcont = [1 1 1 1 1];
            vartitles ={'Div(u)', 'S11','S12','S22','S'};
        elseif strcmp(listname,'KE2D')
            list_out={'Density_rho','X_Momentum','Y_Momentum'};
            scalarnum = 0;
        elseif strcmp(listname,'KE3D')
            list_out={'Density_rho','X_Momentum','Y_Momentum','Z_Momentum'};
            scalarnum = 0;
        elseif strcmp(listname,'drhodx') || strcmp(listname,'dlnrhodx')  || strcmp(listname,'lnrho')
            list_out={'Density_rho'};
            scalarnum = 0;
        elseif strcmp(listname,'mybouy')
            list_out={'Pressure','Density_rho'};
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
            elseif strcmp(listname,'Ymyvortn') || strcmp(listname,'rhoYVG') || strcmp(listname,'YVG') || strcmp(listname,'YV') || strcmp(listname,'XVG') || strcmp(listname,'rhoXVG') || strcmp(listname,'YVuTG') || strcmp(listname,'YVTG') || strcmp(listname,'YVPG')|| strcmp(listname,'YVuG') || strcmp(listname,'XrhoVG') || strcmp(listname,'myXV') || strcmp(listname,'XV') || strcmp(listname,'XVTG') || strcmp(listname,'XVdivuG')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                
                u_var_out(:,:,1)=u_vars_in(:,:,4)./u_vars_in(:,:,1);
                if strcmp(listname,'XVG') || strcmp(listname,'rhoXVG') || strcmp(listname,'XrhoVG') || strcmp(listname,'XV') || strcmp(listname,'myXV') || strcmp(listname,'XVTG') || strcmp(listname,'XVdivuG')
                    u_var_out(:,:,1) = u_var_out(:,:,1)/(1+At)./(u_var_out(:,:,1)/(1+At)+(1.0-u_var_out(:,:,1))/(1-At));
                    u_var_X=u_var_out(:,:,1) ;%/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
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
                if strcmp(listname,'rhoXVG') || strcmp(listname,'rhoYVG') || strcmp(listname,'XrhoVG')
                    u_var_out(:,:,3) = u_var_out(:,:,2);
                    u_var_out(:,:,2) = u_vars_in(:,:,1);
                end
                if strcmp(listname,'XVdivuG')
                    u_var_out(:,:,3) = ddx(uu,delx)+ddy(vv,dely);
                end
                if strcmp(listname,'YVTG') || strcmp(listname,'XVTG')
                    u_var_out(:,:,3) = u_vars_in(:,:,5);
                end
                if strcmp(listname,'YVPG')
                    u_var_out(:,:,3) = u_vars_in(:,:,5) - globvar(:,:);
                end
                if strcmp(listname,'YVuG')
                    u_var_out(:,:,3) = u_vars_in(:,:,2)./u_vars_in(:,:,1);
                end
                if strcmp(listname,'YVuTG')
                    u_var_out(:,:,3) = u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    u_var_out(:,:,4) = u_vars_in(:,:,5);
                end
            elseif strcmp(listname,'baroterms')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                u_var_out(:,:,1) = u_vars_in(:,:,5)./u_vars_in(:,:,1);
                u_var_out(:,:,2) = log(u_vars_in(:,:,1));
                u_var_out(:,:,3) = log(u_vars_in(:,:,5));
                u_var_out(:,:,4) = (ddx(u_vars_in(:,:,1),delx).*ddy(u_vars_in(:,:,5),dely) - ddy(u_vars_in(:,:,1),dely).*ddx(u_vars_in(:,:,5),delx))./u_vars_in(:,:,1).^2;
                u_var_out(:,:,5) = ddx(vv,delx) - ddy(uu,dely);
                u_var_out(:,:,6) = u_var_out(:,:,5).*(ddx(u_vars_in(:,:,1),delx).*ddy(u_vars_in(:,:,5),dely) - ddy(u_vars_in(:,:,1),dely).*ddx(u_vars_in(:,:,5),delx))./u_vars_in(:,:,1).^2;
                %u_var_out(:,:,7) = (ddx(log(u_vars_in(:,:,1)),delx).*ddy(log(u_vars_in(:,:,5)),dely) - ddy(log(u_vars_in(:,:,1)),dely).*ddx(log(u_vars_in(:,:,5)),delx)).*u_vars_in(:,:,5)./u_vars_in(:,:,1);
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
                
                u_vec(:,:,1) =  ddx(log(u_vars_in(:,:,5)),delx).*u_var_out(:,:,1); 
                u_vec(:,:,2) = -ddy(log(u_vars_in(:,:,5)),dely).*u_var_out(:,:,1)-1;                 
                u_vec(:,:,3) =  ddx(log(u_vars_in(:,:,1)),delx); 
                u_vec(:,:,4) =  ddy(log(u_vars_in(:,:,1)),dely); 
                u_vec(:,:,5) =  ddx(log(u_vars_in(:,:,5)),delx).*u_var_out(:,:,1); 
                u_vec(:,:,6) =  ddy(log(u_vars_in(:,:,5)),dely).*u_var_out(:,:,1);                 
            elseif strcmp(listname,'enstterms')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                %u_var_out(:,:,1) = u_vars_in(:,:,4)./u_vars_in(:,:,1);
                u_var_X          = ddx(vv,delx) - ddy(uu,dely);  %temporary vorticity
                u_var_out(:,:,1) = u_var_X.^2/2.0;
                u_var_out(:,:,3) = -(uu.*ddx(u_var_out(:,:,1),delx) + vv.*ddy(u_var_out(:,:,1),dely));
                u_var_out(:,:,4) = -2.0*u_var_out(:,:,1).*(ddx(uu,delx)+ddy(vv,dely));
                u_var_out(:,:,5) = u_var_X.*(ddx(u_vars_in(:,:,1),delx).*ddy(u_vars_in(:,:,5),dely) - ddy(u_vars_in(:,:,1),dely).*ddx(u_vars_in(:,:,5),delx))./u_vars_in(:,:,1).^2;
                u_var_out(:,:,6) = u_var_X/Re.*(  ddx( ddx(ddx(vv,delx),delx) + ddy(ddy(vv,dely),dely) ,delx) - ddy( ddx(ddx(uu,delx),delx) + ddy(ddy(uu,dely),dely) ,dely));
                u_var_out(:,:,2) = u_var_out(:,:,3) + u_var_out(:,:,4) + u_var_out(:,:,5) + u_var_out(:,:,6);
                %u_var_out(:,:,4) = u_var_out(:,:,3) + u_var_out(:,:,5);
                %u_var_out(:,:,8) = u_var_out(:,:,3) + u_var_out(:,:,7);
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
                %u_var_out(:,:,1) = u_var_X;
            elseif strcmp(listname,'vortterms')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                %u_var_out(:,:,1) = u_vars_in(:,:,4)./u_vars_in(:,:,1);
                u_var_out(:,:,2) = ddx(vv,delx) - ddy(uu,dely);
                %u_var_out(:,:,3) = -(uu.*ddx(u_var_out(:,:,2),delx) + vv.*ddy(u_var_out(:,:,2),dely));
                u_var_out(:,:,4) = -u_var_out(:,:,2).*(ddx(uu,delx)+ddy(vv,dely));
                u_var_out(:,:,5) = (ddx(u_vars_in(:,:,1),delx).*ddy(u_vars_in(:,:,5),dely) - ddy(u_vars_in(:,:,1),dely).*ddx(u_vars_in(:,:,5),delx))./u_vars_in(:,:,1).^2;
                u_var_out(:,:,6) = 1.0/Re.*(  ddx( ddx(ddx(vv,delx),delx) + ddy(ddy(vv,dely),dely) ,delx) - ddy( ddx(ddx(uu,delx),delx) + ddy(ddy(uu,dely),dely) ,dely));
                u_var_out(:,:,3) = u_var_out(:,:,4) + u_var_out(:,:,5) + u_var_out(:,:,6);
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
                u_var_out(:,:,1) = u_var_X;
            elseif strcmp(listname,'mybouy')
                u_var_out = u_vars_in(:,:,1);
                u_var_out(3:end-2,:,1) = (u_vars_in(1:end-4,:,1)/6 - 4/3*u_vars_in(2:end-3,:,1) +  4/3*u_vars_in(4:end-1,:,1) - u_vars_in(5:end,:,1)/6)/2/dely;
                u_var_out(1,:,1) = (u_vars_in(2,:,1)-u_vars_in(1,:,1))/dely;
                u_var_out(2,:,1) = (u_vars_in(3,:,1)-u_vars_in(1,:,1))/2/dely;
                u_var_out(end-1,:,1) = (u_vars_in(end,:,1)-u_vars_in(end-2,:,1))/2/dely;
                u_var_out(end,:,1) = (u_vars_in(end,:,1)-u_vars_in(end-1,:,1))/dely;
                u_var_out(:,:,1) = u_var_out(:,:,1) + u_vars_in(:,:,2);
            elseif strcmp(listname,'lnrho')
                u_var_out = log(u_vars_in);
            elseif strcmp(listname,'dYdx')
                uu = u_vars_in(:,:,2)./u_vars_in(:,:,1);
                u_var_out = uu;
                u_var_out(3:end-2,:,1) = (uu(1:end-4,:,1)/6 - 4/3*uu(2:end-3,:,1) +  4/3*uu(4:end-1,:,1) - uu(5:end,:,1)/6)/2/dely;
                u_var_out(1,:,1) = (uu(2,:,1)-uu(1,:,1))/dely;
                u_var_out(2,:,1) = (uu(3,:,1)-uu(1,:,1))/2/dely;
                u_var_out(end-1,:,1) = (uu(end,:,1)-uu(end-2,:,1))/2/dely;
                u_var_out(end,:,1) = (uu(end,:,1)-uu(end-1,:,1))/dely;
            elseif strcmp(listname,'drhodx') || strcmp(listname,'dlnrhodx')
                u_var_out = u_vars_in;
                u_var_out(3:end-2,:,1) = (u_vars_in(1:end-4,:,1)/6 - 4/3*u_vars_in(2:end-3,:,1) +  4/3*u_vars_in(4:end-1,:,1) - u_vars_in(5:end,:,1)/6)/2/dely;
                u_var_out(1,:,1) = (u_vars_in(2,:,1)-u_vars_in(1,:,1))/dely;
                u_var_out(2,:,1) = (u_vars_in(3,:,1)-u_vars_in(1,:,1))/2/dely;
                u_var_out(end-1,:,1) = (u_vars_in(end,:,1)-u_vars_in(end-2,:,1))/2/dely;
                u_var_out(end,:,1) = (u_vars_in(end,:,1)-u_vars_in(end-1,:,1))/dely;
                if strcmp(listname,'dlnrhodx')
                    u_var_out(:,:,1) = u_var_out(:,:,1)./u_vars_in(:,:,1);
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
            elseif strcmp(listname,'strain')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                u_var_out=zeros([size(uu) 5]);
                u_var_out(:,:,1) =  ddx(uu,delx) + ddy(vv,dely);
                u_var_out(:,:,2) =  ddx(uu,delx)-u_var_out(:,:,4)/3;
                u_var_out(:,:,3) = (ddy(uu,delx) + ddx(vv,delx))/2;
                u_var_out(:,:,4) =  ddy(vv,dely)-u_var_out(:,:,4)/3;
                u_var_out(:,:,5) =  sqrt(2*u_var_out(:,:,2).^2 + 4*u_var_out(:,:,3).^2 + 2*u_var_out(:,:,4).^2);
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
            elseif strcmp(listname,'velstuff')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
                u_var_out(:,:,1) = u_var_X;
                u_var_out(:,:,2) = u_var_X;
                u_var_out(:,:,3) = u_var_X;

                u_var_out(:,:,4) = uu.^2+vv.^2;
                u_var_out(:,:,5) = ddx(uu,delx)+ddy(vv,dely);
                u_var_out(:,:,6) = ddx(vv,delx)-ddy(uu,dely);
                
                u_vec(:,:,1)=uu;
                u_vec(:,:,2)=vv;
                u_vec(:,:,3)=-(uu.*ddx(uu,delx) + vv.*ddy(uu,dely));
                u_vec(:,:,4)=-(uu.*ddx(vv,delx) + vv.*ddy(vv,dely));
                
                u_vec(:,:,5) =  ddx(log(u_vars_in(:,:,5)),delx).*u_var_out(:,:,1); 
                u_vec(:,:,6) =  ddy(log(u_vars_in(:,:,5)),dely).*u_var_out(:,:,1); 
                
                u_vec(:,:,5)=-(u_vars_in(:,:,5)./u_vars_in(:,:,1).*ddx(log(u_vars_in(:,:,5)),delx));
                u_vec(:,:,6)=-(u_vars_in(:,:,5)./u_vars_in(:,:,1).*ddy(log(u_vars_in(:,:,5)),dely)+1);
                u_vec(:,:,7)=uu;
                u_vec(:,:,8)=vv;
                u_vec(:,:,1)=u_vec(:,:,3)+u_vec(:,:,5);
                u_vec(:,:,2)=u_vec(:,:,4)+u_vec(:,:,6);
                
            elseif strcmp(listname,'veldecomp')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                
                if douvpoisson==1
                    [u_vec(:,:,1), u_vec(:,:,2)]=mypoissonfftuv(uu,vv,xx,yy);
                else
                    u_temp = ddx(uu,delx) + ddy(vv,dely);
                    u_temp = mypoissonfft(u_temp,xx,yy);
                    u_vec(:,:,1) = ddx(u_temp,delx); % u_irrot
                    u_vec(:,:,2) = ddy(u_temp,dely); % v_irrot
                end
                
                if douvpoisson==1
                    [u_vec(:,:,3), u_vec(:,:,4)]=mypoissonfftuvs(uu,vv,xx,yy);
                else
                    u_temp = -(ddx(vv,delx) - ddy(uu,dely));
                    u_temp = mypoissonfft(u_temp,xx,yy);
                    u_vec(:,:,3) =  ddy(u_temp,dely); % u_rot
                    u_vec(:,:,4) = -ddx(u_temp,delx); % v_rot
                end
                u_vec(:,:,5)=uu;
                u_vec(:,:,6)=vv;
                
                u_var_out(:,:,1)=u_vec(:,:,1).^2+u_vec(:,:,2).^2;
                u_var_out(:,:,2)=u_vec(:,:,3).^2+u_vec(:,:,4).^2;
                u_var_out(:,:,3)=uu.^2+vv.^2;
                u_var_out(:,:,4)=u_var_out(:,:,2)./(u_var_out(:,:,1)+u_var_out(:,:,2));
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
            elseif strcmp(listname,'veldecompcheck')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                
                if douvpoisson==1
                    [u_var_out(:,:,1), u_var_out(:,:,2)]=mypoissonfftuv(uu,vv,xx,yy);
                else
                    u_temp = ddx(uu,delx) + ddy(vv,dely);
                    u_temp = mypoissonfft(u_temp,xx,yy);
                    u_var_out(:,:,1) = ddx(u_temp,delx); % u_irrot
                    u_var_out(:,:,2) = ddy(u_temp,dely); % v_irrot
                end
                
                if douvpoisson==1
                    [u_var_out(:,:,3), u_var_out(:,:,4)]=mypoissonfftuvs(uu,vv,xx,yy);
                else
                    u_temp = -(ddx(vv,delx) - ddy(uu,dely));
                    u_temp = mypoissonfft(u_temp,xx,yy);
                    u_var_out(:,:,3) =  ddy(u_temp,dely); % u_rot
                    u_var_out(:,:,4) = -ddx(u_temp,delx); % v_rot
                end
                
                u_var_out(:,:,5)=uu-u_var_out(:,:,1)-u_var_out(:,:,3);
                u_var_out(:,:,6)=vv-u_var_out(:,:,2)-u_var_out(:,:,4);
                
                u_var_out(:,:,7)=uu;%-u_var_out(:,:,1)-u_var_out(:,:,2);
                u_var_out(:,:,8)=vv;%-u_var_out(:,:,3)-u_var_out(:,:,4);
                
                u_var_out(:,:, 9) = ddx(u_var_out(:,:,1),delx) + ddy(u_var_out(:,:,2),dely);
                u_var_out(:,:,10) = ddx(u_var_out(:,:,2),delx) - ddy(u_var_out(:,:,1),dely);
                u_var_out(:,:,11) = ddx(u_var_out(:,:,3),delx) + ddy(u_var_out(:,:,4),dely);
                u_var_out(:,:,12) = ddx(u_var_out(:,:,4),delx) - ddy(u_var_out(:,:,3),dely);
                u_var_out(:,:,13) = ddx(u_var_out(:,:,5),delx) + ddy(u_var_out(:,:,6),dely);
                u_var_out(:,:,14) = ddx(u_var_out(:,:,6),delx) - ddy(u_var_out(:,:,5),dely);
                u_var_out(:,:,15) = ddx(u_var_out(:,:,7),delx) + ddy(u_var_out(:,:,8),dely);
                u_var_out(:,:,16) = ddx(u_var_out(:,:,8),delx) - ddy(u_var_out(:,:,7),dely);
                
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
            elseif strcmp(listname,'uv') || strcmp(listname,'uvdP')
                if flipxy==1
                    vv=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    uu=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                else
                    uu=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                    vv=u_vars_in(:,:,3)./u_vars_in(:,:,1);
                end
                u_var_out(:,:,1) = uu;
                u_var_out(:,:,2) = ddx(uu,delx);
                u_var_out(:,:,3) = ddy(uu,dely);
                
                u_var_out(:,:,5) = vv;
                u_var_out(:,:,6) = ddx(vv,delx);
                u_var_out(:,:,7) = ddy(vv,dely);
                
                u_var_out(:,:,4) = ddx(vv,delx) - ddy(uu,dely);
                u_var_out(:,:,8) = ddx(uu,delx) + ddy(vv,dely);
                
                u_var_X=u_vars_in(:,:,4)/(1+At)./(u_vars_in(:,:,4)/(1+At)+(u_vars_in(:,:,1)-u_vars_in(:,:,4))/(1-At));
                if strcmp(listname,'uvdP')
                    u_var_out(:,:,9) = u_var_X;
                    u_var_out(:,:,10) = u_vars_in(:,:,1);
                    u_var_out(:,:,11) = u_vars_in(:,:,5);
                    u_var_out(:,:,12) = u_vars_in(:,:,6)*Ma^2;
                    
                    u_var_out(:,:,13) =     u_vars_in(:,:,4)      ./u_vars_in(:,:,1);% + ( (1+sign(yy))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yy) + (1-sign(yy))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yy) );
                    u_var_out(:,:,14) =     u_vars_in(:,:,5)      ./u_vars_in(:,:,1);% + ( (1+sign(yy))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yy) + (1-sign(yy))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yy) );
                    u_var_out(:,:,15) = ddy(u_vars_in(:,:,5),dely)./u_vars_in(:,:,1)+1;% + ( (1+sign(yy))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yy) + (1-sign(yy))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yy) );
                    u_var_out(:,:,16) =     u_vars_in(:,:,5)      ./u_vars_in(:,:,6);
                    %u_var_out(:,:,16) = ddy(u_vars_in(:,:,5),dely)+u_vars_in(:,:,1);
                    %u_var_out(:,:,16) = log(u_vars_in(:,:,5));
                    
                    if normstuff==1
                        u_var_out(:,:,6) = u_var_out(:,:,6) + 1;
                        u_var_out(:,:,8) = u_var_out(:,:,8)-1/Ma^2;
                        %for iji=1:length(xx)
                        %u_var_out(:,iji,5) = u_var_out(:,iji,5) + ( (1+sign(yy))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yy) + (1-sign(yy))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yy) );
                        %u_var_out(:,iji,7) = u_var_out(:,iji,7) - ( (1+sign(yy))/2.*exp(-Ma^2*(1+oAt)*yy) + (1-sign(yy))/2.*exp(-Ma^2*(1-oAt)*yy) )/Ma^2;
                        %u_var_out(:,iji,9) = u_var_out(:,iji,9) - ( (1+sign(yy))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yy) + (1-sign(yy))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yy) );
                        %u_var_out(:,iji,7) = u_var_out(:,iji,9) - ( (1+oAt).*exp(-Ma^2*(1+oAt)*yy) );
                        %u_var_out(:,iji,9) = u_var_out(:,iji,9) - ( (1-oAt).*exp(-Ma^2*(1-oAt)*yy) );
                        %end
                    end
                end
            elseif strcmp(listname,'KE3D')
                u_var_out(:,:,1) = u_vars_in(:,:,2).^2 + u_vars_in(:,:,3).^2 + u_vars_in(:,:,4).^2;
            elseif strcmp(listname,'allrhovars') || strcmp(listname,'adaptvars') || strcmp(listname,'myYVG')|| strcmp(listname,'RTP')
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
        delx=xx(2)-xx(1);
        dely=yy(2)-yy(1);
        if strcmp(listname,'blahblah')
            if flipxy==1
                v_out=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                u_out=u_vars_in(:,:,3)./u_vars_in(:,:,1);
            else
                u_out=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                v_out=u_vars_in(:,:,3)./u_vars_in(:,:,1);
            end
            u_out = ddx(u_out,delx) + ddy(v_out,dely);
            v_out = ddy(u_out,dely);
            u_out = ddx(u_out,delx);
        else
            if flipxy==1
                v_out=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                u_out=u_vars_in(:,:,3)./u_vars_in(:,:,1);
            else
                u_out=u_vars_in(:,:,2)./u_vars_in(:,:,1);
                v_out=u_vars_in(:,:,3)./u_vars_in(:,:,1);
            end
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

    function [u_out] = ddx(u_in,del)
        u_out(:,:)=u_in(:,:);
        u_out(:,3:end-2) = (u_in(:,1:end-4)/6 - 4/3*u_in(:,2:end-3) +  4/3*u_in(:,4:end-1) - u_in(:,5:end)/6)/2/del;
        u_out(:,1)       = (u_in(:,  end-2)/6 - 4/3*u_in(:,  end-1) +  4/3*u_in(:,2      ) - u_in(:,3    )/6)/2/del;
        u_out(:,2)       = (u_in(:,  end-1)/6 - 4/3*u_in(:,      1) +  4/3*u_in(:,3      ) - u_in(:,4    )/6)/2/del;
        u_out(:,end-1)   = (u_in(:,  end-3)/6 - 4/3*u_in(:,  end-2) +  4/3*u_in(:,  end  ) - u_in(:,2    )/6)/2/del;
        u_out(:,end)     = u_out(:,1);
        %u_out(:,1)       = (u_in(:,2)   - u_in(:,1))      /del;
        %u_out(:,2)       = (u_in(:,3)   - u_in(:,1))    /2/del;
        %u_out(:,end-1)   = (u_in(:,end) - u_in(:,end-2))/2/del;
        %u_out(:,end)     = (u_in(:,end) - u_in(:,end-1))  /del;
    end

    function [u_out] = ddy(u_in,del)
        u_out(:,:)=u_in(:,:);
        u_out(3:end-2,:) = (u_in(1:end-4,:)/6 - 4/3*u_in(2:end-3,:) +  4/3*u_in(4:end-1,:) - u_in(5:end,:)/6)/2/del;
        u_out(1,:)       = (u_in(2,:)   - u_in(1,:))      /del;
        u_out(2,:)       = (u_in(3,:)   - u_in(1,:))    /2/del;
        u_out(end-1,:)   = (u_in(end,:) - u_in(end-2,:))/2/del;
        u_out(end,:)     = (u_in(end,:) - u_in(end-1,:))  /del;
    end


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
                for ijk=1:loopx
                    xs_out=[xs_out; xs_out(2:end)+xs_out(end)-xs_out(1)];
                end
                for ijk=1:loopy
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
            for ijk=1:loopx
                u_temp=[u_temp  u_temp(:,2:end)];
            end
            for ijk=1:loopy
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
        for ijk=1:loopx
            x_out=[x_out; x_out(2:end)+x_out(end)-x_out(1)];
        end
        for ijk=1:loopy
            y_out=[y_out; y_out(2:end)+y_out(end)-y_out(1)];
        end
        if flipxy==1
            u_out=u_in';
        else
            u_out=u_in;
        end
        for ijk=1:loopx
            u_out=[u_out  u_out(:,2:end)];
        end
        for ijk=1:loopy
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
            contourf(x_v,y_v,u_v,65,'LineColor','none');  %PLOTTING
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
            cbh=colorbar(colorbarloc);
            %set(cbh,'XTickMode','manual');
            set(cbh,'XTick',[cmin (cmin+cmax)/2 cmax]);
        end
        set(gca,'clim',[cmin,cmax]);
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        if doingslideshow==0
            outerpos = get(gca,'Position');
            set(gca,'Position',outerpos+axesshift)
        end
    end

    function showXcont_gen(x_v, y_v, X_v, cmax)
        if docont==1
            contour(x_v,y_v,u_v,[Xtop Xtop],'LineColor','Color',[180 80 40],'LineWidth',3);  %PLOTTING
            contour(x_v,y_v,u_v,[Xbot Xbot],'LineColor','b','LineWidth',3);  %PLOTTING
            contour(x_v,y_v,u_v,[Xmid Xmid],'LineColor','k','LineWidth',3);  %PLOTTING
        else
            [c1,hc1]=contour3(x_v,y_v,X_v-Xtop+cmax,[cmax cmax],'r');
            [c2,hc2]=contour3(x_v,y_v,X_v-Xbot+cmax,[cmax cmax],'b');
            [c3,hc3]=contour3(x_v,y_v,X_v-Xmid+cmax,[cmax cmax],'k');
            
            % set(hc1,'Color',[215 127 90]/255*1.18)
            % set(hc3,'Color',[90 215 127]/255)
            % set(hc2,'Color',[127 90 255]/255)%*1.18)
            
            set(hc1,'Color',[255 255 255]/255)
            set(hc2,'Color',[255 255 255]/255)
       %     if strcmp(el_myplot,'enstterms') || strcmp(el_myplot,'veldecomp') || strcmp(el_myplot,'veldecompcheck')
                set(hc3,'Color',[50 50 50]/255)
       %     else
       %         set(hc3,'Color',[ 90 215 127]/255)
       %     end
            %set(hc1,'Color',[0 0 0]/255)
            %set(hc2,'Color',[0 0 0]/255)
            %set(hc3,'Color',[255 255 255]/255)
            
            set(hc1,'LineWidth',.1)
            set(hc2,'LineWidth',.1)
            set(hc3,'LineWidth',.1)
        end
    end

    function getXlevs(y_v, X_v)
        inds=X_v(:,1)>=Xtop;
        Xbtop=min(y_v(inds));
        inds=X_v(:,1)>=Xmid;
        Xbmid=min(y_v(inds));
        inds=X_v(:,1)>=Xbot;
        Xbbot=min(y_v(inds));
        
        inds=X_v(:,((end+1)/2+1)/2)<=Xtop;
        Xstop=max(y_v(inds));
        inds=X_v(:,((end+1)/2+1)/2)<=Xmid;
        Xsmid=max(y_v(inds));
        inds=X_v(:,((end+1)/2+1)/2)<=Xbot;
        Xsbot=max(y_v(inds));
    end

    function showvec_gen(x_v,y_v,u_v,v_v,cmin,cmax,adding)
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
            quiver(x_v(1:xstp:end),y_v(1:ystp:end),u_v(1:ystp:end,1:xstp:end),v_v(1:ystp:end,1:xstp:end),'Color',[0 150 0]/255,'LineWidth',2);  %PLOTTING
        else
            [myXX, myYY] =meshgrid(x_v(1:xstp:end),y_v(1:ystp:end));
            myZZ=ones(size(myXX))*cmax+1;
            %quiver3(myXX,myYY,myZZ,u_v(1:ystp:end,1:xstp:end),v_v(1:ystp:end,1:xstp:end),zeros(size(u_v(1:ystp:end,1:xstp:end))),'Color',[90 215 127]/255,'LineWidth',2)  %PLOTTING
            quiver3(myXX,myYY,myZZ,u_v(1:ystp:end,1:xstp:end),v_v(1:ystp:end,1:xstp:end),zeros(size(u_v(1:ystp:end,1:xstp:end))),'Color',[0 0 0]/255,'LineWidth',.1)  %PLOTTING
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
        if adding==1
            mypos=get(gca,'Position');
            %if colorbarloc~=0
            %    cbh=colorbar(colorbarloc,'XTick',[cmin (cmax+cmin)/2 cmax],'XTickMode','manual');
            %end
            set(gca,'clim',[cmin,cmax]);
            set(gca,'FontSize',16)
            set(gca,'Position',mypos);
            outerpos = get(gca,'Position');
            set(gca,'Position',outerpos+axesshift)
        end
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
        maxsz=1;  %maximum marker size... I like 4
        minsz=1;  %minimum marker size... I like 1
        dotorcircle='.'; %  'o' or '.'... or whatever marker you want to plot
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
        
        rgbarray(1,1:3) =  224/255;        %black
        rgbarray(2,1:3) = [60 135 190]/255;   %spec blue
        rgbarray(3,1:3) = [164 40 40]/255;    %spec red
        rgbarray(4,1:3) = [90 192 146]/255;   %spec green
        rgbarray(5,1:3) = [250 212 64]/255;   %spec yellow
        rgbarray(6,1:3) = [164 86 28]/255;    %spec orange
        rgbarray(7,1:3) = [240 120 120]/255;  %vort red
        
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
                if 1==1
                    plot(el_xmax+1,el_ymax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',[0 0 0],'MarkerFaceColor',rgbarray(curc,:))
                else
                    plot(el_xmax+1,el_ymax+1,legdotorcircle,'Markersize',legmarksz,'MarkerEdgeColor',rgbarray(curc,:),'MarkerFaceColor',rgbarray(curc,:))
                end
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
            %  set(hleg,'Interpreter','latex');
            set(hleg,'FontSize',16);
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
            hleg=legend(forleg','Location',domlegendloc);%,'interpreter','latex');
            %set(hleg,'Interpreter','latex');
            set(hleg,'FontSize',16);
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
        %if colorbarloc~=0
        %    cbh=colorbar(colorbarloc,'XTick',[cmin (cmax+cmin)/2 cmax],'XTickMode','manual');
        %end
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
        for ijk=1:loopx
            el_xmax=2*el_xmax-el_xmin;
        end
        for ijk=1:loopy
            el_ymax=2*el_ymax-el_ymin;
        end
    end

    function [xstm_p,ystm_p,cstm_p,xmin_p,xmax_p,ymin_p,ymax_p] = find_plotstems(xstm,ystm,zstm,cstm,dim,xmin,xmax,ymin,ymax,zmin,zmax)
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
        for ijk=1:loopx
            xstm_p = [xstm_p xstm_p+xmax_p-xmin_p];
            ystm_p = [ystm_p ystm_p];
            cstm_p = [cstm_p cstm_p];
            xmax_p = 2*xmax_p-xmin_p;
        end
        for ijk=1:loopy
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

    function plotdenslines(xl,yl,ul,numl,doleg,vartype)
        maxsz=2;  %maximum line size... I like 4
        minsz=2;  %minimum line size... I like 2
        maxcol=0.8;  %  maximum scale for colors... 1 is max... I like 0.8
        nicenum=0;
        
        [szs,rgbarray] = getszcol(max(numl,nicenum),minsz,maxsz,maxcol);
        [szs,junk] = getszcol(numl,minsz,maxsz,maxcol);
        rgbarray(1:numl,:)=rgbarray(max(numl,nicenum):-1:max(numl,nicenum)-numl+1,:);
        
        rgbarray(5,1:3) =  0/255;        %black
        rgbarray(1,1:3) = [60 135 190]/255;   %spec blue
        rgbarray(3,1:3) = [164 40 40]/255;    %spec red
        rgbarray(4,1:3) = [90 192 146]/255;   %spec green
        rgbarray(2,1:3) = [250 212 64]/255;   %spec yellow
        rgbarray(6,1:3) = [164 86 28]/255;    %spec orange
        rgbarray(7,1:3) = [240 120 120]/255;  %vort red
        if vartype==1
            plot((1+sign(yl))/2*(1+oAt).*exp(-Ma^2*(1+oAt)*yl) + (1-sign(yl))/2*(1-oAt).*exp(-Ma^2*(1-oAt)*yl),yl,'k--','LineWidth',maxsz)
        elseif vartype==2
            %plot((1+sign(yl))/2*(1/Ma^2).*exp(-Ma^2*(1+At)*yl) + (1-sign(yl))/2*(1/Ma^2).*exp(-Ma^2*(1-At)*yl),yl,'k--','LineWidth',maxsz)
            plot(yl*0.0,yl,'k--','LineWidth',maxsz)
        else
            %plot((1+sign(yl))/2*(1/Ma^2).*exp(-Ma^2*(1+At)*yl*0.0) + (1-sign(yl))/2*(1/Ma^2).*exp(-Ma^2*(1-At)*yl*0.0),yl,'k--','LineWidth',maxsz)
            plot(yl*0.0,yl,'k--','LineWidth',maxsz)
        end
        forleg(1:length('Base'),1)='Base';
        hold on
        for jj=1:(numl+1)/2
            xind=min(max(round((length(xl)-1)/(abs(numl)-1)*(jj-1))+1,1),length(xl));
            centerline=xl(xind);
            plot(ul(:,xind),yl,'Color',rgbarray(jj,:),'LineWidth',szs(jj))
            tempstr=strcat('x=',num2str(centerline));
            forleg(1:length(tempstr),jj+1)=tempstr;
            hold on
            if abs(centerline)<1.0e-8
                topAtl=0;
                for i=1:length(yl)-1
                    topAtl=max(topAtl,(max(ul(i+1:end,xind))-ul(i,xind))/(max(ul(i+1:end,xind))+ul(i,xind)));
                end
                topAth=0;
                for i=length(yl):-1:2
                    topAth=max(topAth,(ul(i,xind)-min(ul(1:i-1,xind)))/(ul(i,xind)+min(ul(1:i-1,xind))));
                end
            end
            if abs(centerline-0.5)<1.0e-8
                botAtl=0;
                for i=1:length(yl)-1
                    botAtl=max(botAtl,(max(ul(i+1:end,xind))-ul(i,xind))/(max(ul(i+1:end,xind))+ul(i,xind)));
                end
                botAth=0;
                for i=length(yl):-1:2
                    botAth=max(botAth,(ul(i,xind)-min(ul(1:i-1,xind)))/(ul(i,xind)+min(ul(1:i-1,xind))));
                end
            end
        end
        hold off
        set(gca,'ylim',[min(yl) max(yl)])
        if densmax>densmin
            set(gca,'xlim',[densmin densmax])
        end
        set(gca,'FontSize',16)
        mypos=get(gca,'Position');
        if doleg==1
            hleg = legend(forleg','Location','BestOutside');%,'interpreter','latex');
            % set(hleg,'Interpreter','latex');
            set(hleg,'FontSize',16);
        end
        if doasp==1
            set(gca,'PlotBoxAspectRatio',[xasp,yasp,zasp]);
        end
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);
        outerpos = get(gca,'Position');
        set(gca,'Position',outerpos+axesshift)
    end

    function plotxlines(xl,yl,ul,numl,doleg)
        maxsz=2;  %maximum line size... I like 4
        minsz=2;  %minimum line size... I like 2
        maxcol=0.8;  %  maximum scale for colors... 1 is max... I like 0.8
        nicenum=0;
        
        [szs,rgbarray] = getszcol(max(numl,nicenum),minsz,maxsz,maxcol);
        [szs,junk] = getszcol(numl,minsz,maxsz,maxcol);
        rgbarray(1:numl,:)=rgbarray(max(numl,nicenum):-1:max(numl,nicenum)-numl+1,:);
        
        rgbarray(5,1:3) =  0/255;        %black
        rgbarray(1,1:3) = [60 135 190]/255;   %spec blue
        rgbarray(3,1:3) = [164 40 40]/255;    %spec red
        rgbarray(4,1:3) = [90 192 146]/255;   %spec green
        rgbarray(2,1:3) = [250 212 64]/255;   %spec yellow
        rgbarray(6,1:3) = [164 86 28]/255;    %spec orange
        rgbarray(7,1:3) = [240 120 120]/255;  %vort red
        for jj=1:numl
            xind=min(max(round((length(xl)-1)/(abs(numl)-1)*(jj-1))+1,1),length(xl));
            centerline=xl(xind);
            plot(yl,ul(:,xind),'Color',rgbarray(jj,:),'LineWidth',szs(jj))
            tempstr=strcat('x=',num2str(centerline));
            forleg(1:length(tempstr),jj)=tempstr;
            hold on
            if strcmp(el_myplot,'rho') && abs(centerline)<1.0e-8
                topAtl=0;
                for i=1:length(yl)-1
                    topAtl=max(topAtl,(max(ul(i+1:end,xind))-ul(i,xind))/(max(ul(i+1:end,xind))+ul(i,xind)));
                end
                topAth=0;
                for i=length(yl):-1:2
                    topAth=max(topAth,(ul(i,xind)-min(ul(1:i-1,xind)))/(ul(i,xind)+min(ul(1:i-1,xind))));
                end
            end
            if strcmp(el_myplot,'rho') && abs(centerline-0.5)<1.0e-8
                botAtl=0;
                for i=1:length(yl)-1
                    botAtl=max(botAtl,(max(ul(i+1:end,xind))-ul(i,xind))/(max(ul(i+1:end,xind))+ul(i,xind)));
                end
                botAth=0;
                for i=length(yl):-1:2
                    botAth=max(botAth,(ul(i,xind)-min(ul(1:i-1,xind)))/(ul(i,xind)+min(ul(1:i-1,xind))));
                end
            end
            if strcmp(el_myplot,'dYdx') && abs(centerline)<1.0e-8
                topxhi=max(yl((ul(:,xind)>1.0e-2)));
                topxlo=min(yl((ul(:,xind)>1.0e-2)));
            end
            if strcmp(el_myplot,'dYdx') && abs(centerline-0.5)<1.0e-8
                botxhi=max(yl((ul(:,xind)>1.0e-2)));
                botxlo=min(yl((ul(:,xind)>1.0e-2)));
            end
        end
        hold off
        set(gca,'xlim',[min(yl) max(yl)])
        set(gca,'FontSize',16)
        mypos=get(gca,'Position');
        if doleg==1
            hleg = legend(forleg','Location','BestOutside');%,'interpreter','latex');
            % set(hleg,'Interpreter','latex');
            set(hleg,'FontSize',16);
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
        nicenum=0;
        
        [szs,rgbarray] = getszcol(max(numl,nicenum),minsz,maxsz,maxcol);
        szs(1:numl)=szs(max(numl,nicenum)-numl+1:max(numl,nicenum));
        rgbarray(1:numl,:)=rgbarray(max(numl,nicenum)-numl+1:max(numl,nicenum),:);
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
            % set(hleg,'Interpreter','latex');
            set(hleg,'FontSize',16);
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

    function [newu, newv]=mypoissonfftuv(myu,myv,myx,myy)
        newu=myu;
        newv=myv;
        
        Lx=max(myx)-min(myx);
        Ly=max(myy)-min(myy)+myy(2)-myy(1);
        nx=length(myx)-1;
        ny=length(myy)-1;
        
        kx=2*pi/Lx*[0:(nx/2-1) (-nx/2):(-1)];
        ky=2*pi/Ly*[0:(ny/2-1) (-ny/2):(-1)];
        
        [kxx,kyy]=meshgrid(kx,ky);
        
        delsq=(kxx.^2+kyy.^2);
        delsq(1,1)=1.0;
        
        uuse=myu(1:end-1,1:end-1);
        vuse=myv(1:end-1,1:end-1);
        
        uhat=fft2(uuse);
        vhat=fft2(vuse);

        uihat=(kxx.^2.*uhat+kxx.*kyy.*vhat)./delsq;
        vihat=(kxx.*kyy.*uhat+kyy.^2.*vhat)./delsq;
        
        newu(1:end-1,1:end-1)=real(ifft2(uihat));
        newv(1:end-1,1:end-1)=real(ifft2(vihat));
        
        newu(1:end-1,end)=newu(1:end-1,1);
        newv(1:end-1,end)=newv(1:end-1,1);
        
        newu(end,1:end)=newu(end-1,1:end);
        newv(end,1:end)=newv(end-1,1:end);   
    end

    function [newu, newv]=mypoissonfftuvs(myu,myv,myx,myy)
        newu=myu;
        newv=myv;
        
        Lx=max(myx)-min(myx);
        Ly=max(myy)-min(myy)+myy(2)-myy(1);
        nx=length(myx)-1;
        ny=length(myy)-1;
        
        kx=2*pi/Lx*[0:(nx/2-1) (-nx/2):(-1)];
        ky=2*pi/Ly*[0:(ny/2-1) (-ny/2):(-1)];
        
        [kxx,kyy]=meshgrid(kx,ky);
        
        delsq=(kxx.^2+kyy.^2);
        delsq(1,1)=1.0;
        
        uuse=myu(1:end-1,1:end-1);
        vuse=myv(1:end-1,1:end-1);
        
        uhat=fft2(uuse);
        vhat=fft2(vuse);
        
        vshat= (kxx.^2.*vhat-kxx.*kyy.*uhat)./delsq;
        ushat=(-kxx.*kyy.*vhat+kyy.^2.*uhat)./delsq;
        
        newu(1:end-1,1:end-1)=real(ifft2(ushat));
        newv(1:end-1,1:end-1)=real(ifft2(vshat));
        
        newu(1:end-1,end)=newu(1:end-1,1);
        newv(1:end-1,end)=newv(1:end-1,1);
        
        newu(end,1:end)=newu(end-1,1:end);
        newv(end,1:end)=newv(end-1,1:end);   
    end

    function [myv]=mypoissonfft(myrhs,myx,myy)
        myv=zeros(size(myrhs));
        delx=myx(2)-myx(1);
        dely=myy(2)-myy(1);
        Lx=max(myx)-min(myx);
        Ly=max(myy)-min(myy);
        nx=length(myx)-1;
        ny=length(myy)-1;
        
        kx=2*pi/Lx*[0:(nx/2-1) (-nx/2):(-1)];
        ky=2*pi/Ly*[0:(ny/2-1) (-ny/2):(-1)];
        
        [kxx,kyy]=meshgrid(kx,ky);
        
        delsq=-(kxx.^2+kyy.^2);
        delsq(1,1)=1.0;
        fuse=myrhs(1:end-1,1:end-1);
        
        fhat=fft2(fuse);
        myv(1:end-1,1:end-1)=real(ifft2(fhat./delsq));
        myv(1:end-1,end)=myv(1:end-1,1);
        myv(end,1:end)=myv(1,1:end);
    end

    function [myv]=mypoisson(myrhs, hlocs, mymeth)
        
        mythresh=1.0e-2;%*min(hlocs(:));
        
        myv=myrhs*0.0;
        
        resid = Lumf(myv,myrhs,hlocs);
        curres = max(abs(resid(:)))/max(abs(myrhs(:)));
        %curres = 1.0;
        
        i=0;
        while curres>mythresh && i<10000
            i=i+1;
            if mod(i,100)==0
                display(['meth=', num2str(mymeth) ,' i=',num2str(i),' res=',num2str(curres)])
            end
            if mymeth==1
                v_new = Jac_step(myv,myrhs,hlocs);
            elseif mymeth==3
                v_new = GS_step(myv,myrhs,hlocs);
            elseif mymeth==2
                v_new = RBGS_step(myv,myrhs,hlocs);
            end
            %curres = max(abs(myv(:)-v_new(:)))/max(abs(myv(:)));
            myv = v_new;
            resid = Lumf(myv,myrhs,hlocs);
            curres = max(abs(resid(:)))/max(abs(myrhs(:)));
        end
        display(['meth=', num2str(mymeth) ,' i=',num2str(i),' res=',num2str(curres)])
    end

    function [vloc_new] = Jac_step(vloc_old,rhsloc,hlocs)
        omloc = 2.0/3.0;
        vloc_new = Half_step(vloc_old,rhsloc,hlocs,1,1,1,1);
        vtemp = Half_step([vloc_old(:,end-1), vloc_old(:,1:2)],[rhsloc(:,end-1), rhsloc(:,1:2)],hlocs,1,1,1,1);
        vloc_new(:,1) = vtemp(:,2);
        vloc_new(:,end) = vtemp(:,2);
        vloc_new = vloc_old + omloc*(vloc_new-vloc_old);
        vloc_new(1,:)=vloc_new(2,:);
        vloc_new(end,:)=vloc_new(end-1,:);
    end

    function [vloc_new] = GS_step(vloc_old,rhsloc,hlocs)
        vloc_new = vloc_old;
        for ii=2:length(vloc_old(:,1))-1
            vtemp = Half_step([vloc_new(ii-1:ii+1,end-1), vloc_new(ii-1:ii+1,1:2)],[rhsloc(ii-1:ii+1,end-1), rhsloc(ii-1:ii+1,1:2)],hlocs,1,1,1,1);
            vloc_new(ii,1) = vtemp(2,2);
            vloc_new(ii,end) = vtemp(2,2);
            for jj=2:length(vloc_old(1,:))-1
                vloc_new(ii-1:ii+1,jj-1:jj+1) = Half_step(vloc_new(ii-1:ii+1,jj-1:jj+1),rhsloc(ii-1:ii+1,jj-1:jj+1),hlocs,1,1,1,1);
            end
        end
        vloc_new(1,:)=vloc_new(2,:);
        vloc_new(end,:)=vloc_new(end-1,:);
    end

    function [vloc_new] = RBGS_step(vloc_old,rhsloc,hlocs)
        vloc_new = vloc_old;
        vloc_new = Half_step(vloc_new,rhsloc,hlocs,1,2,1,2);
        vloc_new = Half_step(vloc_new,rhsloc,hlocs,2,2,2,2);
        vtemp = Half_step([vloc_new(:,end-1), vloc_new(:,1:2)],[rhsloc(:,end-1), rhsloc(:,1:2)],hlocs,1,1,1,1);
        vloc_new(:,1) = vtemp(:,2);
        vloc_new(:,end) = vtemp(:,2);
        
        vloc_new = Half_step(vloc_new,rhsloc,hlocs,1,2,2,2);
        vloc_new = Half_step(vloc_new,rhsloc,hlocs,2,2,1,2);
        vtemp = Half_step([vloc_new(:,end-1), vloc_new(:,1:2)],[rhsloc(:,end-1), rhsloc(:,1:2)],hlocs,1,1,1,1);
        vloc_new(:,1) = vtemp(:,2);
        vloc_new(:,end) = vtemp(:,2);
        
        vloc_new(1,:)=vloc_new(2,:);
        vloc_new(end,:)=vloc_new(end-1,:);
    end

    function [vloc_str] = Half_step(vloc_ol,rhslc,hlcs,strti,stpi,strtj,stpj)
        vloc_str = vloc_ol;
        vloc_str(1+strti:stpi:end-1,1+strtj:stpj:end-1) = 0.5/(1/hlcs(1)^2+1/hlcs(2)^2)*...
            (vloc_ol(strti:stpi:end-2,1+strtj:stpj:end-1)/hlcs(1)^2 + ...
            vloc_ol(2+strti:stpi:end,1+strtj:stpj:end-1)/hlcs(1)^2 + ...
            vloc_ol(1+strti:stpi:end-1,strtj:stpj:end-2)/hlcs(2)^2 + ...
            vloc_ol(1+strti:stpi:end-1,2+strtj:stpj:end)/hlcs(2)^2 - ...
            rhslc(1+strti:stpi:end-1,1+strtj:stpj:end-1));
    end

    function [resid] = Lumf(uloc,rhslc,hlcs)
        resid=uloc*0.0;
        resid(2:end-1,2:end-1) = (uloc(1:end-2,2:end-1)-2*uloc(2:end-1,2:end-1)+uloc(3:end,2:end-1))/hlcs(1)^2 + ...
            (uloc(2:end-1,1:end-2)-2*uloc(2:end-1,2:end-1)+uloc(2:end-1,3:end))/hlcs(2)^2 - ...
            rhslc(2:end-1,2:end-1);
        resid(2:end-1,1)       = (uloc(1:end-2,1)-2*uloc(2:end-1,1)+uloc(3:end,1))/hlcs(1)^2 + ...
            (uloc(2:end-1,end)-2*uloc(2:end-1,1)+uloc(2:end-1,2))/hlcs(2)^2 - ...
            rhslc(2:end-1,1);
        resid(2:end-1,end)     = (uloc(1:end-2,end)-2*uloc(2:end-1,end)+uloc(3:end,end))/hlcs(1)^2 + ...
            (uloc(2:end-1,end-1)-2*uloc(2:end-1,end)+uloc(2:end-1,1))/hlcs(2)^2 - ...
            rhslc(2:end-1,end);
    end


end
