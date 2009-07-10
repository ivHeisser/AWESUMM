function BP_error(iter)
close all
%close all hidden

%Info on types of plots, 
  cntnum=100;   %sets number of contours
  vectoryn=1;   %1-yes, otherwise no, used to plot vectors over first velocity plot
  space=1;      %used to space out vectors
  fileformat = '.fig';
  setsurfscale =1;   %0-want to set scale for surface/line plots, 1-default
  surfscale = 1e-3;   %set scale for surface/line plots
  savefile = 0;  %1-if want figure saved to file, 0-don't save to file
  dt_write = 0.01;   %used for plotting analytic solution
  analyticsoln=0;      %1-want to plot analytic solution of eta
  colorabaropt = 1;     %if 1, colorbar is on
  j_max_vector = 3;      %j_max for velocity vector plot


%To get path

local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl 'post_process']

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)

%Parameters for inter3d
global mrkcl mrksz
mrkcl = [0,0,0];
mrksz = 1;
eps=0.0 ;
bounds=[0];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum='s';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

eta_temp=[1, 2, 3, 4];
file_nobp='hpe_simple_nobp_dt8_BIG.';
file_bp_beg='hpe_simple_bp_eta';
file_bp_end='_dt8.';

jmax_end=0;
nx_end=0;
ny_end=0;
nz_end=0;
%find jmax to size matrix
for i=1:length(eta_temp)
    eta_v(i) = geteta(eta_temp(i));
    file_bp = [file_bp_beg, num2str(eta_temp(i)),file_bp_end];
    [jmax_find(i), nx_find(i), ny_find(i), nz_find(i)]=getjmax(file_bp);    
    if jmax_find(i)>jmax_end
        jmax_end=jmax_find(i);
        nx_end = nx_find(i);
        ny_end = ny_find(i);
        nz_end = nz_find(i);
    end
end

uvar_bp = zeros(nx_end, ny_end, length(eta_temp));
uvar_nobp = zeros(nx_end, nx_end, length(eta_temp));
x_bp=zeros(nx_end, 1, length(eta_temp));
x_nobp=zeros(nx_end, 1, length(eta_temp));
y_bp=zeros(ny_end, 1, length(eta_temp));
y_nobp=zeros(nx_end, 1, length(eta_temp));
z_bp=0;
z_nobp=0;
%get bp data
for i=1:length(eta_temp)
    eta_v(i) = geteta(eta_temp(i));
    j_range= [0 jmax_find(i)];
    file_bp = [file_bp_beg, num2str(eta_temp(i)),file_bp_end];
    
    size(uvar_bp(1:nx_find(i), 1:ny_find(i), i))
    size(x_bp(1:nx_find(i), 1, i))
    size(y_bp(1:ny_find(i), 1, i))
    size(z_bp)
    disp('here2')
   
    [uvar_bp(1:ny_find(i), 1:nx_find(i), i),x_bp(1:nx_find(i), 1, i),y_bp(1:ny_find(i), 1, i),z_bp]=getvar(file_bp, j_range);
    %get no bp data
    [uvar_nobp(1:nx_find(i), 1:nx_find(i), i),x_nobp(1:nx_find(i), 1, i),y_nobp(1:nx_find(i), 1, i),z_nobp]=getvar(file_nobp, j_range);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%Plotting
x00=0.5;
y00=-1;
ind_zone_size = zeros(length(eta_temp));
for i=1:length(eta_temp)
[ind_zone_temp]=getzone(y_bp(1:ny_find(i), 1, i), y00);
ind_zone_size(i)=length(ind_zone_temp);
clear ind_zone_temp
end

ind_zone = zeros(max(ind_zone_size), length(eta_temp));
for i=1:length(eta_temp)
[ind_nobp(i)]=pickslice(x00, x_nobp(1:nx_find(i), 1, i));
[ind_bp(i)]=pickslice(x00, x_bp(1:nx_find(i), 1, i));
[ind_zone(1:ind_zone_size(i), i)]=getzone(y_bp(1:ny_find(i), 1, i), y00);
end
%plotxslice(ind_nobp, ind_bp, ind_zone, uvar_nobp, x_nobp, y_nobp, z_nobp, uvar_bp, x_bp, y_bp, z_bp, eta_v, eta_temp)
ploterrorconvergence(ind_nobp, ind_bp, ind_zone, uvar_nobp, x_nobp, y_nobp, z_nobp, uvar_bp, x_bp, y_bp, z_bp, eta_v, eta_temp)
  

    function [uvar,x,y,z]=getvar(file, j_range1)
        var='U';
        [uvar,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,var,j_range1,station_num, procnum);
      
    end


    function [jmax1, nx, ny, nz]=getjmax(file)
        var='U';
        m=5;
        j_range1=[0 10];
        [uvar,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,var,j_range1,station_num, procnum);
        %pause
        jmax1=log(nx/m)/log(2) + 1;
    end

    function [eta_out]=geteta(eta_in)
        eta_str=['1e-', num2str(eta_in)];
        eta_out=str2num(eta_str);
    end

    function [ind]=pickslice(x0, x)
        ind=find(x(:, 1)==x0);
    end

    function [ind]=getzone(y, y0)
        ind=find(y(:, 1)>=y0);
    end
        

    function plotxslice(ind_nobp1, ind_bp1, ind_zone1, uvar_nobp1, x_nobp1, y_nobp1, z_nobp1, uvar_bp1, x_bp1, y_bp1, z_bp1, eta_v1, eta_temp1)
        subplot(2, 1, 1)
        
        for i=1:length(eta_temp1)
        semilogy(y_nobp(1:nx_find(i), 1, i), abs(uvar_nobp1(:, ind_nobp1(i), i)-uvar_bp1(ind_zone1(i), ind_bp1(i), i)),'Linewidth', 2)
        hold all
        end
        title('Error for Different Penalization Parameters', 'fontsize', 20, 'fontweight', 'b')
        xlabel('z', 'fontsize', 20, 'fontweight', 'b')
        ylabel('Error', 'fontsize', 20, 'fontweight', 'b')
        set(gca,  'FontSize',20)
        hold off
        
        subplot(2, 1, 2)
        for i=1:length(eta_temp1)
        plot(y_bp1(1:ny_find(i), 1, i), uvar_bp1(:, ind_bp1(i), i), 'Linewidth', 2)
        legendtext(i, :) = ['\eta_{pen}=', num2str(eta_v1(i), '%10.0e')];
        hold all
        %legend(legendtext(i, :))
        end
        legendtextfinal=cellstr(legendtext);
        plot(y_nobp1(1:ny_find(end), 1, end), uvar_nobp1(:, ind_nobp1(i), end), 'Linewidth', 2)
        title('Velocity Profiles for Different Penalization Parameters', 'fontsize', 20, 'fontweight', 'b')
        xlabel('z', 'fontsize', 20, 'fontweight', 'b')
        ylabel('U(z)', 'fontsize', 20, 'fontweight', 'b')
        legend(legendtextfinal,'No BP')
%         legendtext(1, :)
%         pause
%         legend(legendtext(1,:), '2', '3', '4','No BP')
        axis([-1.2, 0, min(uvar_nobp(:, ind_nobp1(i), end)), max(uvar_nobp1(:, ind_nobp1(i), end))])
        set(gca,  'FontSize',20)
        hold off
        
    end

    function ploterrorconvergence(ind_nobp1, ind_bp1, ind_zone1, uvar_nobp1, x_nobp1, y_nobp1, z_nobp1, uvar_bp1, x_bp1, y_bp1, z_bp1, eta_v1, eta_temp1)
        error=zeros(size(eta_v1));
        for  i=1:length(eta_temp1)
            uvar_bp_temp=reshape(uvar_bp1(ind_zone1(1:ind_zone_size(i), i),1:nx_find(i), i), nx_find(i), nx_find(i));
            uvar_nobp_temp=reshape(uvar_nobp1(1:nx_find(i), 1:nx_find(i), i), nx_find(i), nx_find(i));
            error(i)=sqrt(sum(sum((uvar_nobp_temp-uvar_bp_temp).^2)))/length(uvar_nobp_temp(:));  %/max(max(u_var1(:, :)))
        end
        
        figure
        loglog(eta_v1, error, 'Linewidth', 2)
        title('Error Convergence', 'fontsize', 20, 'fontweight', 'b')
        xlabel('\eta_{pen}', 'fontsize', 20, 'fontweight', 'b')
        ylabel('Error', 'fontsize', 20, 'fontweight', 'b')
    end

end






%   hold on
%   loglog(etav, max(error)*etav.^(1/4), 'r', 'Linewidth', 2)
%     name=['TempImages/', 'errorconv_noslip', num2str(iter)]
%      saveas(gcf, name)
%   figure
% subplot(221)
%  contourf(x1(:, 1), y1(:, 1), abs(u_var1(:, :)-u_var2(ind0, :)))
%    colorbar
% subplot(222) 
%   contourf(x1(:, 1),y1(:, 1), abs(u_var1(:, :)-u_var3(ind0, :)))
%     colorbar
% subplot(223)  
%   contourf(x1(:, 1),y1(:, 1), abs(u_var1(:, :)-u_var4(ind0, :)))
%     colorbar
% subplot(224)  
%   contourf(x1(:, 1),y1(:, 1), abs(u_var1(:, :)-u_var5(ind0, :)))
% 
%   colorbar


