% c_wlt_1d plots only a selected direction specified with plot_dir
%
%
% args:
%    file       output file namestm
%    j_range    = [j_min j_max] (range of levels to plot )
%    eps        plot only valuse > eps (if<0  percent of wlt coeff. range)
%    bounds     = [xmin xmax ymin ymax zmin zmax] plot within bounds
%    fig_type   'coeff' = plot wlt coefficents, 'grid' = plot grid, 'solution' = plot solution
%    plot_dir   1 = x, 2 = y, 3 = z
%    obstacle   'none' = no obstacle plot, 'sphere', 'cylinder' 
%    az, el     azimuth and elevation for the direction to look at the plot
%    slev       level of isosurface choosed (in % of maximum value)
%    plot_comp  ux, uy, uz, wx, wy, wz, magu, magw
%    station_num         station # (ie. the number of the output file
%    fignum     figure number to use for output
%   x0 - coordinate and the slise half thickness, e.g.  x0=[x y z del];
%   n0 - array of vectors normal to the slice planes, e.g. n0=[[0 1 1]' [0 1 -1]']; 
%   spm:        's' - read single file 'results/FILE.STATION_NUM.res'
%               'p' - read parallel files: 'results/FILE.STATION_NUM.p0.res', etc.
%
%
function data = c_wlt_1d(file,j_range,eps,bounds,fig_type,plot_dir, ...
		       obstacle,az,el,slev,plot_comp,station_num,fignum,x0,n0, spm)
global RYB
global Umn
global Zmn Zmx
global xh yh zh uh % for UQ use

% 'it looks like we do not need it to be global'
% global mrkcl mrksz                                % marker color, marker size

color_scheme = 0;                                  % 0 standard, 1 - for vorticity


% if mrkcl == []                                    % set marker color
%    mrkcl = 'r'
% end
%stb if mrksz == []                                    % set marker size
%   mrksz = 0.5
% end

mrkcl = 'k';
mrksz = 1.0;

if nargin == 16      % s/p marker present
  spmarker = spm;
elseif nargin == 15  % default single processor file
  spmarker = 's';
end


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


if ( (~strcmp(fig_type, 'coeff')) & (~strcmp(fig_type, 'grid' )) & (~strcmp(fig_type, 'solution')) )
  fprintf(1,'Unknown fig_type: %s \n',fig_type);  
  return
end


if ( strcmp(plot_comp , 'ux') )                   % set plot_component,
  plot_component = 'Velocity_u_@t';               %  which is the name
elseif ( strcmp(plot_comp , 'uy' ))               %  of the actual variable
  plot_component = 'Velocity_v_@t';               %  from .res file
elseif ( strcmp(plot_comp , 'uz') )
  plot_component = 'Velocity_w_@t';
elseif ( strcmp(plot_comp , 'wx') )
  plot_component = 'Vorticity_u';
elseif ( strcmp(plot_comp , 'wy' ))
  plot_component = 'Vorticity_v';
elseif ( strcmp(plot_comp , 'wz') )
  plot_component = 'Vorticity_w';
elseif ( strcmp(plot_comp , 'magu' ))
  if( ~strcmp(fig_type , 'solution') )
    error('Error: ''magu'' only supported for fig_type == ''solution'' ');
  end
  plot_component = 'magu';
elseif ( strcmp(plot_comp , 'magw') )
  if( ~strcmp(fig_type , 'solution') )
    error('Error: ''magw'' only supported for fig_type == ''solution'' ');
  end
  plot_component = 'magw';
else                                              % default behavior
  plot_component =  plot_comp;
  fprintf(1,'Opening variable: %s \n',plot_comp);  
end


fprintf(1,'  range of levels to plot: %d to %d  \n', j_min , j_max );
fprintf(1,'  eps = %f          (plot only values > eps)(if<0  percent of wlt coeff. range)\n', eps );
fprintf(1,'  bounds = [ %f %f  %f %f %f %f ]\n', bounds );
fprintf(1,'  fig_type = %s          (''coeff'' or ''grid'' or ''solution'')\n',fig_type);
%fprintf(1,'  plot_type = %s          (''surf'' or ''contour'' )\n',plot_type);
fprintf(1,'  component plot = %s\n',plot_component);
fprintf(1,'  station # = %d\n',station_num);
fprintf(1,'  figure : %d         (number to use for output)\n', fignum );





%
%------- Coefficients ---------------------
%
% required variables:
%  xstm, ystm, cstm, stm_indx, dim, nz
%  xmin, xmax, ymin, ymax, zmin, zmax, time
% if( strcmp(fig_type , 'coeff') )
%   
%   [xstm,ystm,cstm,stm_indx,dim,nz,xmin, xmax, ymin, ymax, zmin, zmax, time, np] ...
%       = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spmarker);
%   
%   
%   fprintf('time = %12.8f\n', time); % 6/7/07 addition
%   
%   %figure(fignum)
%   if(dim == 3 )
%     plotdim = 3;
%     for zslice = 1:nz
%       [aaa] = find(stm_indx(:,plotdim) == zslice )
%       if( length(aaa) > 0 )
% 	
% 	stem3(xstm(aaa),ystm(aaa),abs(cstm(aaa))); 
% 	set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
% 	title('Wavelet Coefficients');
% 	%xlabel('x');
% 	%ylabel('y');
% 	fprintf(' zSlice = %d\n', zslice );
% 	inp = input(' Show next active Zslice? y/n [y]: ','s');
% 	if strcmpi(inp,'n')
% 	  break
% 	end
%       end
%     end
%   else %dim == 2
%     clf
%     stem3(xstm,ystm,abs(cstm),'fill'); % Original line
%     set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
%     title('Wavelet Coefficients')
%     %xlabel('x');
%     %ylabel('y');
%   end
% end %if( strcmp(fig_type , 'coeff') )
% 
% 


%
%------------ Grid ---------------------------------------------------------
%
% required variables:
%  xstm, ystm, zstm, stm_indx, dim, nz
%  xmin, xmax, ymin, ymax, zmin, zmax
% if( strcmp(fig_type , 'grid') )
%   
%   [xstm,ystm,zstm,cstm,stm_indx,dim,nz,xmin,xmax,ymin,ymax,zmin,zmax,time,np] ...
%       = res2matlab(file,eps,bounds,plot_component,j_min,j_max,station_num,x0,n0,spmarker);
% 
%   fprintf('time = %12.8f\n', time);     % 6/7/07 addition
%   
%    
%     
%   if( strcmp(plot_type , 'contour'))
%     if dim == 3
%       plotdim = 3;
%       for zslice = 1:nz
% 	[aaa] = find(stm_indx(:,plotdim) == zslice );
% 	set(cla,'nextplot','replace')
% 	clf;
% 	plot(xstm(aaa),ystm(aaa),'o','Markersize',mrksz,'MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl);
% 	set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
%     set(gca,'PlotBoxAspectRatio',[(xmax-xmin),(ymax-ymin),1])
% 
% 	axis('equal');
% 	axis([xmin xmax ymin ymax]);
% 	%              view(0,90);
% 	%              shading interp;
% 	view(az,el);
% 	set(gcf,'renderer','zbuffer');
% 	if( nz ~= 1 )
% 	  title(['Grid, zSlice =' , num2str(zslice) ])
% 	  fprintf(' Grid = %d\n', zslice );            
% 	else
% 	  %title(['Solution' ])
% 	end
% 	%xlabel('x')
% 	%ylabel('y')
% 	set(gca,'clim',[zmin,zmax])
% 	if( nz ~= 1 ) 
% 	  inp = input(' Show next active Zslice? y/n [y]: ','s');
% 	  if strcmpi(inp,'n')
% 	    break
% 	  end
% 	end
%       end
%     else
%       plot(xstm,ystm,'o','MarkerEdgeColor',mrkcl,'MarkerFaceColor',mrkcl,'Markersize',mrksz);
%       set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
%       set(gca,'PlotBoxAspectRatio',[(xmax-xmin),(ymax-ymin),1])
%       %xlabel('x');
%       %ylabel('y');
%     end
%   end  
%   title('Grid')
%   
% end %if( strcmp(fig_type , 'grid') )





%
%--------------- Solution---------------------------------------------------
%
% required variables:
%  u,x,y,z,nx,ny,nz,dim
if( strcmp(fig_type , 'solution') )

  [u,x,y,z,nx,ny,nz,dim,time] ...
      =  inter3d(file,eps,bounds,plot_component,[j_min,j_max],station_num,spmarker);
 
  xh=x;
  yh=y;
  zh=z;
  uh=u;
 
 
  fprintf('time = %12.8f\n', time);     % 6/7/07 addition
  
 
  fprintf(1,'size(u) =');
  disp(size(u));
  fprintf(1,'nz = %d\n',nz)
  
  
  
  if size(bounds,2) == 6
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
    if(dim == 3 )
      zmin=min(z);
      zmax=max(z);
    end
  end 
  

  % Set up plot 
  set(cla,'nextplot','replace')
  clf;
  l1=0.1;b1=0.1;w1=0.75;h1=0.75;
  ax1 = axes('position',[l1,b1,w1,h1]);
  set(ax1,'fontsize',18);   
  
  % Plot for prescribed direction
  if( plot_dir == 1)
    plot(x,u(1,:,1),'xb')
    data.x=x;
    data.u=u(1,:,1);
  elseif ( plot_dir == 2)
    plot(y,u(:,1,1),'xb')
    data.x=y;
    data.u=u(:,1,1);
  elseif ( plot_dir == 3)
    size(z);
    up = reshape(u(1,1,:),size(z));
    size(u(1,1,:));
    plot (z,up,'sr')
    data.x=z;
    data.u=up;
  else
    disp('Plot direction must be between 1 and 3.')
  end
      
%     for zslice = 1:nz
%       contourf(x,y,u(:,:,zslice),100,'Linecolor','none')
%       if color_scheme == 1 
% 	vor_pal;
% 	wmax = max(max(abs(u(:,:,zslice))))
% 	wmin = -wmax;
%       else
% 	wmin = min(min(u(:,:,zslice)))
% 	wmax = max(max(u(:,:,zslice)))
%       end
%       axis([xmin xmax ymin ymax]);
%       caxis([wmin wmax]);
%       view(0,90);
%       ax2 = axes('position',[l1+w1+0.02,b1+0.02,0.03,h1*0.92]);
%       set(ax2,'fontsize',16);
%       colorbar(ax2,'peer',ax1);
%       set(gcf,'renderer','zbuffer');
%       if( nz ~= 1 )
% 	title(['Solution, zSlice =' , num2str(zslice) ])
% 	fprintf(' zSlice = %d\n', zslice );            
%       else
% 	title(['Solution' ])
%       end
%       %xlabel('x')
%       %ylabel('y')
%       set(gca,'clim',[wmin,wmax])
%       if( nz ~= 1 ) 
% 	inp = input(' Show next active Zslice? y/n [y]: ','s');
% 	if strcmpi(inp,'n')
% 	  break
% 	end
%       end
%     end
%     
%                                       
%   hold off
  
end %if( strcmp(fig_type , 'solution') )
