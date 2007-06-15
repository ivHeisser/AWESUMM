% plot output from poisson_3d.out
%
%
% args 
%    file       output file namestm
%    j_range    = [j_min j_max] (range of levels to plot )
%    eps        plot only valuse > eps (if<0  percent of wlt coeff. range)
%    bounds     = [xmin xmax ymin ymax zmin zmax] plot within bounds
%    fig_type   'coeff' = plot wlt coefficents, 'grid' = plot grid, 'solution' = plot solution
%    plot_type  'surf' = surface plots, 'contour' = contour plots, 'isosurface' = plot isosurface
%               'slice' = sliceomatic
%    obstacle   'none' = no obstacle plot, 'sphere', 'cylinder' 
%    az, el     azimuth and elevation for the direction to look at the plot
%    slev       level of isosurface choosed (in % of maximum value)
%    plot_comp ux, uy, uz, wx, wy, wz, magu, magw
%    station_num         station # (ie. the number of the output file
%    fignum     figure number to use for output
%   x0 - coordinate and the slise half thickness, e.g.  x0=[x y z del];
%   n0 - array of vectors normal to the slice planes, e.g. n0=[[0 1 1]' [0 1 -1]']; 

%
%
function pl = c_wlt_3d(file,j_range,eps,bounds,fig_type,plot_type,obstacle,az,el,slev,plot_comp,station_num,fignum,x0,n0)

global mrkcl mrksz

color_scheme = 0 % 0 standard, 1 - for vorticity

if isempty(mrkcl)
    mrkcl = 'r'
end
if isempty(mrksz)
    mrksz = 1
end
    

if size(j_range,2) == 1  
    j_min=j_range;
    j_max=j_range;
elseif size(j_range,2) == 2  
    j_min=j_range(1);
    j_max=j_range(2);
else
    j_min=0;
    j_max=20;
end

    if ( strcmp(fig_type , 'coeff') ) % strcmp : compare strings
    ifig = 1;
elseif ( strcmp(fig_type , 'grid' ))
    ifig = 2;
elseif ( strcmp(fig_type , 'solution') )
    ifig =  3;
else
    fprintf(1,'Unknown fig_type: %s \n',fig_type);  
    return
end


    if ( strcmp(plot_comp , 'ux') ) % strcmp : compare strings
       plot_component = 'Velocity_u_@t'
elseif ( strcmp(plot_comp , 'uy' ))
       plot_component = 'Velocity_v_@t'
elseif ( strcmp(plot_comp , 'uz') )
       plot_component = 'Velocity_w_@t'
elseif ( strcmp(plot_comp , 'wx') ) % strcmp : compare strings
       plot_component = 'Vorticity_u'
elseif ( strcmp(plot_comp , 'wy' ))
       plot_component = 'Vorticity_v'
elseif ( strcmp(plot_comp , 'wz') )
       plot_component = 'Vorticity_w'
elseif ( strcmp(plot_comp , 'magu' ))
       if( ifig ~= 3 )
               error('Error: ''magu'' only supported for fig_type == ''solution'' ');
       end
       plot_component = 'magu'
elseif ( strcmp(plot_comp , 'magw') )
        if( ifig ~= 3 )
               error('Error: ''magw'' only supported for fig_type == ''solution'' ');
       end
      plot_component = 'magw'
else
    plot_component =  plot_comp 
    fprintf(1,'Opening variable: %s \n',plot_comp);  
    %return
end
    fprintf(1,'plot_comp : %s \n', plot_comp)
    fprintf(1,'plot_component : %s \n', plot_component)

hdr_len =0
form = 0 %this will be set in read_asciihdr()
file
[hdr_len,form,endianness] = read_asciihdr(file,station_num)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Echo input
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fprintf(1,'Results file : %s\n', file ); 
if ( form == 0 )
    fprintf(1,'Reading binary file\n');
else
    fprintf(1,'Reading ascii file\n');
end
fprintf(1,'range of levels to plot: %d to %d  \n', j_min , j_max );
fprintf(1,' eps = %f          (plot only values > eps)(if<0  percent of wlt coeff. range)\n', eps );
fprintf(1,'bounds = [ %f %f  %f %f %f %f ]\n', bounds );
fprintf(1,'fig_type = %s          (''coeff'' or ''grid'' or ''solution'')\n',fig_type);
fprintf(1,'ifig = %d',ifig);
fprintf(1,'plot_type = %s          (''surf'' or ''contour'' )\n',plot_type);
%fprintf(1,'#equations = %d   (# of variable to plot )\n',ie);
fprintf(1,' component plot = %s\n',plot_component);
fprintf(1,'station # = %d\n',station_num);
fprintf(1,'figure : %d         (number to use for output)\n', fignum );

%
% Read in the results file if we are going to plot either the wlt coefficients or just the grid
%
if ifig ~= 3     % ~= not equal to
    fmin=10^16;
    fmax=-10^16;
    % read top of file
    if form == 0  %------------------- reading unformated file
        ffl= ['results' slsh 'c' file sprintf('%04.0f',station_num) '.res']
        fid = fopen(ffl,'rb','n'); %original line
%        fid = fopen(ffl,'r','l');
        %read over the ascii header
        % we add 4 bytes for the end record label put by fortran
        tmp = fread(fid,hdr_len+4,'char');
        clear tmp;
        dummyInteger = fread(fid,1,'int32');
        arr = fread(fid,2,'int32');
        dim = arr(1);        
        n_wlt_fmly = arr(2);
        dummyInteger = fread(fid,2,'int32');
        arr = fread(fid,6*(n_wlt_fmly+1)+2+4*dim+9,'int32');      
        wlt_fmly=[1:n_wlt_fmly+1];
        n_prdct(wlt_fmly)          = arr(wlt_fmly+0*(n_wlt_fmly+1));
        n_updt(wlt_fmly)           = arr(wlt_fmly+1*(n_wlt_fmly+1));
        n_assym_prdct(wlt_fmly)    = arr(wlt_fmly+2*(n_wlt_fmly+1));
        n_assym_updt(wlt_fmly)     = arr(wlt_fmly+3*(n_wlt_fmly+1));
        n_assym_prdct_bnd(wlt_fmly)= arr(wlt_fmly+4*(n_wlt_fmly+1));
        n_assym_updt_bnd(wlt_fmly) = arr(wlt_fmly+5*(n_wlt_fmly+1));
        n_var_saved = arr(6*(n_wlt_fmly+1)+1);
        saved_vort  = arr(6*(n_wlt_fmly+1)+2);
        nxyz(1:dim) = arr(6*(n_wlt_fmly+1)+2+[1:dim]);
        mxyz(1:dim) = arr(6*(n_wlt_fmly+1)+2+dim+[1:dim]);
        prd(1:dim) =  arr(6*(n_wlt_fmly+1)+2+2*dim+[1:dim])
        xyz_grid(1:dim) = arr(6*(n_wlt_fmly+1)+2+3*dim+[1:dim])
        j_mn    = arr(6*(n_wlt_fmly+1)+2+4*dim+1);
        j_mx    = arr(6*(n_wlt_fmly+1)+2+4*dim+2);
        j_lev   = arr(6*(n_wlt_fmly+1)+2+4*dim+3);
        nwlt    = arr(6*(n_wlt_fmly+1)+2+4*dim+4);
	    it      = arr(6*(n_wlt_fmly+1)+2+4*dim+5); 
        iwrite  = arr(6*(n_wlt_fmly+1)+2+4*dim+6); 
        n_var   = arr(6*(n_wlt_fmly+1)+2+4*dim+7)
        n_integrated  = arr(6*(n_wlt_fmly+1)+2+4*dim+8)
        n_time_levels = arr(6*(n_wlt_fmly+1)+2+4*dim+9)
        dummyInteger = fread(fid,2,'int32');
        arr = fread(fid,2,'double');
	dummyInteger = fread(fid,1,'int32');% read fortran record end/beginning
        t = arr(1)
        dt = arr(2)
    else  %-------------------- reading formated file !NOT updaed yet
        ffl= ['results' slsh 'c' file sprintf('%04.0f',station_num) '.res']
        fid = fopen(ffl);
        arr = fscanf(fid,'%f %f',[24,1]);
        dim = arr(1);
        n_prdct = arr(2);
        n_updt  = arr(3);
        n_assym_prdct = arr(4);
        n_assym_updt  = arr(5);
        n_assym_prdct_bnd = arr(6);
        n_assym_updt_bnd  = arr(7);
        n_var_saved        = arr(8);
        saved_vort = arr(9);
	nx      = arr(10);
	ny      = arr(11);
	nz      = arr(12);
	mx      = arr(13);
	my      = arr(14);
	mz      = arr(15);
        ix_prd  = arr(16);
        iy_prd  = arr(17);
        iz_prd  = arr(18);
        ix_grid  = arr(19);
        iy_grid  = arr(20);
        iz_grid  = arr(21);
        j_mx     = arr(22);
        j_lev    = arr(23);
        nwlt     = arr(24);
    end
    %
    %check some things
    %
    %saved vort should be 1 if we saved vorticity 
    % set the number of componenents in the vorticity. (1 for 2D or 3 for 3D)
    if(saved_vort == 1 )
        n_saved_vort= (3-mod(dim,3) )
    else
        n_saved_vort = 0
    end
    fprintf(1,'Number of vars saved: %d\n',n_var_saved );  
    fprintf(1,'Number of components of vorticity saved: %d\n',n_saved_vort);  
    
    %make sure ie is less than the number of vars saved plus 1 (2D) or 3(3D) vars for vorticity. 
 %   if(ie > (n_var_saved + n_saved_vort ) )  
 %       error(sprintf('error, equation number exceeds number of variables in data file : %i > %i ',ie, (n_var_saved + n_saved_vort)  ))
 %   end  
    
    
    %
    % Read in the rest of the file
    %
    
    if form == 0  %------------------- reading unformated file
       xxyz=zeros(max(nxyz)+1,dim);
       for idim=1:dim
          dummyInteger = fread(fid,1,'int32');% read fortran record end/beginning
	  xxyz(1:nxyz(idim)+1,idim)=fread(fid,nxyz(idim)+1,'double');
	  dummyInteger = fread(fid,1,'int32');% read fortran record end/beginning 
        end
%        yy=fread(fid,nxyz(2)+1,'double');
%        if(dim == 3 )
%            dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
%            zz=fread(fid,nxyz(3)+1,'double');
%        end
%        dummyInteger = fread(fid,1,'int32'); % read fortran record end
        nwlt_lev(1:j_lev+1) = 0;
        nread = 0;
        for j = 1:j_lev
            for wlt_type = min([j-1,1]):2^dim-1
            for face_type = 0:3^dim-1
            for j_df = j:j_lev
                dummyInteger = fread(fid,1,'int32'); % read fortran record end/beginning
                len = fread(fid,1,'int32');
                dummyInteger = fread(fid,1,'int32'); % read fortran record end/beginning
                if len > 0
                    dummyInteger = fread(fid,1,'int32'); % read fortran record beginning
                    arri = fread(fid,len,'int32');
                    dummyInteger = fread(fid,2,'int32'); % read fortran record end/beginning
                    arrixyz = fread(fid,len,'int32');
                    dummyInteger = fread(fid,1,'int32'); % read fortran record end/beginning
                    indx_i(nread+1:nread+len) = arri;
                    indx_ixyz(nread+1:nread+len) = arrixyz;
                    nread = nread + len;
                end
             end
             end 
             end
             nwlt_lev(j+1) = nread;
        end
        i_p(1:dim+1) = 1;
        for idim = 1:dim
            i_p(idim+1) = i_p(idim)*(1+nxyz(idim));
        end
        for i = 1:nwlt
            ixyz = fix(mod(indx_ixyz(i)-1,i_p(2:dim+1))./i_p(1:dim));
	        indx_xyz(i,1:dim) = ixyz(1:dim);
%            indx_x(i) = ixyz(1);
%            indx_y(i) = ixyz(2);
%            if dim ==3
%                indx_z(i) = ixyz(3);
%            end
        end
        n_var
        dummyReal=fread(fid,1,'int32');
        scl = fread(fid,n_var,'double');
        dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
        n_var_wlt_fmly=fread(fid,n_var,'int32');

        dummyReal=fread(fid,1,'int32');
        % read in the ie''th saved variable (skiping past anything before it)
	     u_variable_name = 'initial_value'
             plot_component
             i_p = 1;
 	     while(  isempty( findstr(plot_component, u_variable_name)) & i_p <= n_var)
            dummyReal=fread(fid,2,'int32');
            u_variable_name = fscanf(fid,'%c',[1,32])
            %dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
            dummyReal=fread(fid,2,'int32');
		    c  = fread(fid,nwlt,'double');
            dummyReal=fread(fid,1,'int32');
		    i_p = i_p +1
         end
        dummyReal=fread(fid,1,'int32');
        status = fclose(fid);
        
    else  %-------------------- reading formated file !NOT updated yet
        %---------------------- not set up yet, need to be modified analogously to unformatted one
        lv_intrnl = fscanf(fid,'%i %i %i %i',[j_lev+1,1]);
        iarr = fscanf(fid,'%i %i %i %i',[4*dim*(j_lev),1]);
        for j = 1:j_lev
            lv_bnd(1:2,1:2*dim,j)=reshape(iarr(4*dim*(j-1)+1:4*dim*(j)),2,2*dim);
        end
	for ii = 1:dim
           xx   = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[nx+1,1]);
           yy   = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[ny+1,1]);
           if(dim == 3 )
              zz   = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[nz+1,1]);
           end
	end
        indx_x = fscanf(fid,'%i %i %i %i %i %i %i %i %i %i',[nwlt,1]);
        indx_y = fscanf(fid,'%i %i %i %i %i %i %i %i %i %i',[nwlt,1]);
        if(dim == 3 )
            indx_z = fscanf(fid,'%i %i %i %i %i %i %i %i %i %i',[nwlt,1]);
        end
        for i=1:ie
            c    = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[nwlt,1]);
        end
        status = fclose(fid);
    end 
    
    %if eps < 0 we reset it and use abs(eps) as percentage based on range of wlt coeffs
    if eps < 0 
        minc = min(c)
        maxc = max(c)
        eps = minc + abs(eps)*(maxc-minc);
        fprintf(1,'Using eps = %d \d',eps);
    end
    
    
    j_min = max([1,j_min]);
    j_max = min([j_max,j_lev]);
    
    j = min([j,j_lev]);
    
    disp('periodic vector');
    disp(prd);
%     for ii=1:dim
%         if(prd(ii)==1) 
%             disp('periodic in x_' ii '-direction') 
%         end
%        if(prd(2)==1) 
%            disp('periodic in y-direction') 
%        end
%        if(dim == 3 & prd(3)==1) 
%            disp('periodic in z-direction') 
%        end
%    end
    
    
    % make arrays x,y and z that are the real space location of the active wavelet collocation points
    fprintf(1,'nwlt = %d',nwlt);
    fprintf(1,'nx = %d\n',nxyz(1));
fprintf('max(indx_x) %d\n',max(indx_xyz(:,1)))
fprintf('min(indx_x) %d\n',min(indx_xyz(:,1)))
    

for idim = 1:dim
   xyz(1:nwlt,idim)=xxyz(indx_xyz(1:nwlt,idim)+1,idim); %Initial lines
end
%   x(1:nwlt)=xx(indx_x(1:nwlt)+1);  %Initial lines
%   y(1:nwlt)=yy(indx_y(1:nwlt)+1);
%   if(dim == 3 )
%       z(1:nwlt)=zz(indx_z(1:nwlt)+1);
%   end

    % Set the bounds if we only want to plot a subregion
    if size(bounds,2) == 6
        xmin=bounds(1);
        xmax=bounds(2);
        ymin=bounds(3);
        ymax=bounds(4);
        zmin=bounds(5);
        zmax=bounds(6);
    else
        xyzmin(1:dim)=min(xxyz(:,1:dim));
        xyzmax(1:dim)=max(xxyz(:,1:dim));
%        ymin=min(xxyz(:,2));
%        ymax=max(xxyz(:,2));
%        if(dim == 3 )
%            zmin=min(zz);
%            zmax=max(zz);
%        end
    end 
    
    % Make arrays of the points that are >= eps 
    istm=0;
    for j=j_min:j_max
        [ii] = find( abs(c( indx_i(nwlt_lev(j)+1:nwlt_lev(j+1)) )) >= eps ); %find internal points >= eps
        if ~isempty( ii )
            len = length(ii);
            for idim = 1:dim
                xyzstm(istm+1:istm+len,idim)=xxyz(indx_xyz(ii+nwlt_lev(j),idim)+1,idim); %save the physical x location of the point
            end
%                        ystm(istm+1:istm+len)=yy(indx_y(ii+nwlt_lev(j))+1); %save the physical y location of the point
%            if( dim == 3) 
%                stm_indx(istm+1:istm+len,1:3) = [indx_x(ii+nwlt_lev(j))'+1, indx_y(ii+nwlt_lev(j))'+1, indx_z(ii+nwlt_lev(j))'+1 ];
%                zstm(istm+1:istm+len)=zz(indx_z(ii+nwlt_lev(j))+1); %save the physical z location of the point
%            end
            cstm(istm+1:istm+len)=c(indx_i(ii+nwlt_lev(j))); %save the wlt coiffient at the point
            j_coeff(istm+1:istm+len)=j;
            istm=istm+len;
        end
    end
    if dim == 3 & exist('x0') & exist('n0') % find the grid points between planes
        nplanes=size(n0,2);
        for i =1:nplanes
            n0(:,i)=n0(:,i)./norm(n0(:,i),2);
        end
        n0;
        igrd=zeros(size(xstm));
        for i = 1:nplanes
            [ii]=find ( abs((xstm-x0(1)).*n0(1,i)+(ystm-x0(2)).*n0(2,i)+(zstm-x0(3)).*n0(3,i)) <= x0(4));
            igrd(ii)=1;
        end
        [ii]=find( igrd == 1); 
        xstm=xyzstm(ii,1);
        ystm=xyzstm(ii,2);
        zstm=xyzstm(ii,3);
        cstm=cstm(ii);
        stm_indx=stm_indx(ii);
        istm=length(xstm);
    end
    if  istm  == 0 
        fprintf(1,'Zero wlt Coefficients > eps, Raise the value of eps. exiting...\n')
        return
    end
    fprintf(1,'# coeff''s above eps = %d \n', length(xyzstm))
end % if ifig ~= 3
%
%------- Plotting grid and solution for points with coefficients > eps  --
%
if( ifig == 1 )
    figure(1)
    
    if(dim == 3 ) 
        plotdim = 3;
        for zslice = 1:nz
            [aaa] = find(stm_indx(:,plotdim) == zslice );
            if( length(aaa) > 0 )

%                stem3(xstm(aaa),ystm(aaa),abs(cstm(aaa)),'fill'); % Original line
                stem3(xstm(aaa),ystm(aaa),abs(cstm(aaa))); 
                set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
                title('Wavelet Coefficients');
                %xlabel('x');
                %ylabel('y');
                fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );
                pause;
            end
        end
    elseif(dim == 2)
        clf
       stem3(xstm,ystm,abs(cstm),'fill'); % Original line
        set(gca,'xlim',[xyzmin(1),xyzmax(1)],'ylim',[xyzmin(2),xyzmax(2)]);
        title('Wavelet Coefficients')
        %xlabel('x');
        %ylabel('y');
    else
        clf
        stem(xyzstm(:,1),abs(cstm),'fill'); % Original line
        set(gca,'xlim',[xyzmin(1),xyzmax(1)]);
        title('Wavelet Coefficients')
        %xlabel('x');
        %ylabel('y');

    end
end 

%
%------------ Grid -------------------  
%
if( ifig == 2 )
    figure(3)
    %clf  
    if(strcmp(plot_type , 'isosurface'))
      if( dim == 3 )
        plot3(xstm,ystm,zstm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz)
        set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]); 
        set(gca,'PlotBoxAspectRatio',[1 1 1])
        grid on
        view(az,el);
        %xlabel('x');
        %ylabel('y');
        %zlabel('z');
      else
        plot(xstm,ystm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
        set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        %xlabel('x');
        %ylabel('y');
      end

    elseif(strcmp(plot_type , 'surf'))
      plotdim = 3;
       if( dim == 3 )
         [aaa] = find(stm_indx(:,plotdim) >= nxyz(3)/2 )
         pause
         plot3(xstm(aaa),ystm(aaa),zstm(aaa),'o','Markersize',mrksz,'MarkerEdgeColor',mrkcl,'MarkerEdgeColor',mrkcl)
         set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[0,zmax]);
        %xlabel('x');
        %ylabel('y');
        %zlabel('z');
         grid on
      else
        plot(xstm,ystm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
        set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        %xlabel('x');
        %ylabel('y');
      end
      view(az,el);


    elseif( strcmp(plot_type , 'contour'))
       if dim == 3
           plotdim = 3;
           for zslice = 1:nxyz(3)
              [aaa] = find(stm_indx(:,plotdim) == zslice );
              set(cla,'nextplot','replace')
              clf;
              plot(xstm(aaa),ystm(aaa),'o','Markersize',mrksz,'MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl);
              set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);

              axis('equal');
              axis([xmin xmax ymin ymax]);
%              view(0,90);
%              shading interp;
              view(az,el);
              set(gcf,'renderer','zbuffer');
              if( nxyz(3) ~= 1 )
                title(['Grid, zSlice =' , num2str(zslice) ])
                fprintf('Grid = %d (hit <CR> for next active Zslice )\n', zslice );            
              else
                %title(['Solution' ])
              end
              %xlabel('x')
              %ylabel('y')
              set(gca,'clim',[zmin,zmax])
              if( nxyz(3) ~= 1 ) 
                pause;
              end
           end
       else
           plot(xyzstm(:,1),xyzstm(:,2),'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
           set(gca,'xlim',[xyzmin(1),xyzmax(1)],'ylim',[xyzmin(2),xyzmax(2)]);
           %xlabel('x');
           %ylabel('y');
       end

    elseif( strcmp(plot_type , 'plot'))
%           plot(xyzstm(:,1),j_coeff,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
           plot(xyzstm(:,1),j_coeff,'.b','markersize',mrksz);
           set(gca,'xlim',[xyzmin(1),xyzmax(1)]);
           %xlabel('x');
           %ylabel('y');
    end


   title('Grid')

end



%
%--------------- Solution -----------------
%
if( ifig == 3 )

%'     
    [u,x,y,z,nx,ny,nz,dim]=  inter3d(file,eps,bounds,plot_component,j_max,station_num,form,endianness);
    
    if ( dim == 2 ) & (strcmp(plot_type  , 'isosurface'))
        plot_type = 'surf';
    end
  
    if ( dim == 2 ) & (strcmp(plot_type  , 'slice'))
        plot_type = 'surf';
    end
    
    size(u)
    fprintf(1,'nz = %d\n',nz)

    figure(2)
  %  contour(u)
  %  shg

    if (dim==3)
      if (size(bounds,2)==6)
        xmin=bounds(1);
        xmax=bounds(2);
        ymin=bounds(3);
        ymax=bounds(4);
        zmin=bounds(5);
        zmax=bounds(6);
      else
        xmin=min(x);
        xmax=max(x);
        ymin=min(y);
        ymax=max(y);
        zmin=min(z);
        zmax=max(z);
      end
    end 
    if (dim==2)
      if (size(bounds,2)==4)
        xmin=bounds(1);
        xmax=bounds(2);
        ymin=bounds(3);
        ymax=bounds(4);
    else
        xmin=min(x);
        xmax=max(x);
        ymin=min(y);
        ymax=max(y);
      end						       
    end 
    if (dim==1)
      if (size(bounds,2)==2)
        xmin=bounds(1);
        xmax=bounds(2);
    else
        xmin=min(x);
        xmax=max(x);
      end
    end 
    
    if (dim==1)						      
      plot_type='plot';
    end
    % I do not what these line are for?? I did not put them here.. D.G.
    %nu = 0.01
    %x = (1/nu)*(1+x);
    
        if( strcmp(plot_type  , 'surf'))
         if( nz ~= 1 ) % if nz ~=1 we assume dim == 3
           zmin=min(min(min(u)));
           zmax=max(max(max(u)));
         else
           zmin=min(min(u));
           zmax=max(max(u));
         end
         if( zmin == zmax ) 
           zmin = zmin -1;
           zmax= zmax +1;
         end
         zmin=min(min(min(u)));
         zmax=max(max(max(u)));

         nz
          for zslice = 1:nz
             set(cla,'nextplot','replace')
             clf;
            l1=0.1;b1=0.1;w1=0.75;h1=0.75;
              ax1 = axes('position',[l1,b1,w1,h1]);
            surface(x,y,u(:,:,zslice));
            shading interp;
            view(az,el);
            % for vorticity to look nice use :    vor_pal;
            %  wmax = max(max(abs(u(:,:,zslice))))
              caxis([zmin zmax]);
              %ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
              %set(ax2,'fontsize',16);
              set(gcf,'renderer','zbuffer');
            set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax],'zlim',[zmin,zmax]);
            set(gca,'PlotBoxAspectRatio',[1 1 1])
            %set(gca,'View',[40 30])
            %colorbar(ax2,'peer',ax1);
            mycolorbar('vert');
            zlabel('solution')
            if( nz ~= 1 )
              title(['Solution, zSlice =' , num2str(zslice) ])
              fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
            else
              title(['Solution' ])
            end
            %xlabel('x')
            %ylabel('y')
            set(gca,'clim',[zmin,zmax])
            if( nz ~= 1 ) 
               pause;
            end
          end

        elseif( strcmp(plot_type , 'contour'))
           for zslice = 1:nz
              set(cla,'nextplot','replace')
              clf;
              l1=0.1;b1=0.1;w1=0.75;h1=0.75;
              ax1 = axes('position',[l1,b1,w1,h1]);
              set(ax1,'fontsize',16); 
              mycontourf(x,y,u(:,:,zslice),100); %was 32 contour levels
              if color_scheme == 1 
                  vor_pal;
                  wmax = max(max(abs(u(:,:,zslice))))
                  wmin = -wmax;
              else
                  wmin = min(min(u(:,:,zslice)))
                  wmax = max(max(u(:,:,zslice)))
              end
              axis([xmin xmax ymin ymax]);
              caxis([wmin wmax]);
              view(0,90);
              ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
              set(ax2,'fontsize',16);
              colorbar(ax2,'peer',ax1);
              set(gcf,'renderer','zbuffer');
           if( nz ~= 1 )
              title(['Solution, zSlice =' , num2str(zslice) ])
              fprintf('zSlice = %d (hit <CR> for next active Zslice )\n', zslice );            
           else
              title(['Solution' ])
           end
           %xlabel('x')
           %ylabel('y')
           set(gca,'clim',[wmin,wmax])
           if( nz ~= 1 ) 
              pause;
            end
           end

        elseif(  strcmp(plot_type , 'isosurface'))
          clf;
          % Smooth data
             ws(:,:,:) = smooth3(u(:,:,:));
          clear w;

          % Set up coordinate grid
          wmin = min(min(min(ws(:,:,:))));
          wmax = max(max(max(ws(:,:,:))));
          wmin=0;
          wmax=1;
          s = [0 0 0];
          s(1) = size(ws,1);
          s(2) = size(ws,2);
          s(3) = size(ws,3);
          x=linspace(xmin,xmax,s(1));
          y=linspace(ymin,ymax,s(2));
          z=linspace(zmin,zmax,s(3));
          [x,y,z]=meshgrid(x,y,z);
          slev = wmin+slev./100.*(wmax-wmin)
          %slev = [0.15 0.75]


	  % Plot the obstacle
          % -----------------

        if( strcmp(obstacle  , 'sphere'))
	    [x1,y1,z1] = sphere(20);
            x1=0.5.*x1; y1=0.5.*y1; z1=0.5.*z1;
            surf(x1,y1,z1,'FaceColor',[0.8 0.8 0.8], 'EdgeColor', 'none')
        elseif( strcmp(obstacle  , 'cylinder'))
	    [x1,y1,z1] = cylinder;
            x1=0.5.*x1; y1=0.5.*y1; z1=(xmax-xmin)*(z1-0.5);
            surf(x1,y1,z1,'FaceColor',[0.8 0.8 0.8], 'EdgeColor', 'none')
        elseif( strcmp(obstacle  , 'none'))
            fprintf(1,'None obstacle plot \n');
        else
            fprintf(1,'Unknown obstacle: %s \n',plot_type);  
            return
        end


          % Plot isosurfaces
             opengl autoselect
             %hold on
	        for i=1:length(slev)
                slev
                hold on
                hiso1 = patch(isosurface(x,y,z,ws(:,:,:), slev(i),ws(:,:,:)),'FaceColor', 'interp','FaceAlpha', 0.5, 'EdgeColor', 'none');
		        %hiso2 = patch(isosurface(x,y,z,ws(:,:,:),-slev(i),ws(:,:,:)),'FaceColor', 'interp','FaceAlpha', 0.5, 'EdgeColor', 'none');
		        set(hiso1,'SpecularExponent',15);
		        %set(hiso2,'SpecularExponent',15);
		        isonormals(x,y,z,ws(:,:,:),hiso1);
		        %isonormals(x,y,z,ws(:,:,:),hiso2);
             end
             hold off
             view(az,el);
             
             if( dim == 2 )
                 vor_pal;
                 caxis([-wmax,wmax]);
            else
                 colormap jet
                 caxis([0 , wmax]);
            end
            colormap jet
            caxis([wmin , wmax]);

             colorbar('vert');
             daspect([1,1,1]);
             lighting phong;
             [ylight,xlight,zlight] = sph2cart(az,el,1);
             light('Position',[xlight+1  -ylight+1  zlight+1],'Style','infinite');
             light('Position',[xlight-1  -ylight-1  zlight+1],'Style','infinite');
             alpha(0.5) 
             alphamap('increase',.3) 
             axis([xmin xmax ymin ymax zmin zmax]);
             %xlabel('X');ylabel('Y');zlabel('Z');
             set(gcf,'Renderer','OpenGL');
             %title('Solution')   
             %xlabel('x')
             %ylabel('y')
             grid on;
             set(gca,'clim',[wmin,wmax])
         elseif(  strcmp(plot_type , 'slice'))
             figure(fignum)
             clf;
             sliceomatic(u)
         elseif(  strcmp(plot_type , 'plot'))	
         %   set(cla,'nextplot','replace')
            clf;
          %  l1=0.1;b1=0.1;w1=0.75;h1=0.75;
          %  ax1 = axes('position',[l1,b1,w1,h1]);
          %  set(ax1,'fontsize',16); 
        length(u),length(x)
		plot(x,u,'.k','markersize',mrksz)
   	    umean = mean(u);
	    ymax=max(u);
	    du = 0.05*(ymax-umean);					      
            ymin = min(u) - du;
	    ymax = ymax + du;
            axis([xmin xmax ymin ymax]);
          %  ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
            set(gca,'fontsize',16);
%            set(gcf,'renderer','zbuffer');
         else 
            fprintf(1,'Unknown plot_type: %s \n',plot_type);  
            return
         end %(  strcmp(plot_type))

    hold off


end

function [hdr_len,form,endianness] = read_asciihdr(file,station_num)  
    
        fprintf(1,'Reading ascii header'); 
        ffl= ['results' slsh 'c' file sprintf('%04.0f',station_num) '.res']
        fid = fopen(ffl);
        
        arr = fscanf(fid,'%1c',[1,1024]);
        l = findstr(arr,'@');
        if( isempty( l ) )
            error('Error reading ascii hdr, No header found :\n');
        end
        hdr_len = l(1);
        %fprintf(1,'ascii hdr:\n %25c',arr(1:hdr_len));
        % read from header if file is formatted or unformatted
        if( ~isempty( findstr('FORMAT=FORMATTED',arr(1:hdr_len))))
            form = 1;
            fprintf(1,'File is formatted.\n');
        elseif( ~isempty( findstr('FORMAT=UNFORMATTED',arr(1:hdr_len)))) 
            form = 0;
            fprintf(1,'File is unformatted.\n');
        else 
            error('Error reading ascii hdr, No FORMAT= string found :\n');
        end
        
        % read from header if file is big or small endian if it is unformatted
        if( form == 0)
            if( ~isempty( findstr('ENDIENNESS=SMALL',arr(1:hdr_len))))
                endianness = 'small';
                fprintf(1,'Unformatted file has small endian byte order.\n');
            elseif( ~isempty( findstr('ENDIENNESS=BIG',arr(1:hdr_len)))) 
                endianness = 'big';
                fprintf(1,'Unformatted file has big endian byte order.\n');
            else 
                error('Error reading ascii hdr, No FORMAT= string found :\n');
            end
        end
        
       
        
