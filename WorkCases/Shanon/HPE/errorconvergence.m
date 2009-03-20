function errorconvergence(iter)
close all
%close all hidden

%Info on types of plots, 
  cntnum=100;   %sets number of contours
  vectoryn=1;   %1-yes, otherwise no, used to plot vectors over first velocity plot
  space=5;      %used to space out vectors
  fileformat = '.fig';
  setsurfscale = 1;   %0-want to set scale for surface/line plots, 1-default
  surfscale = 1e-4;   %set scale for surface/line plots
  savefile = 0;  %1-if want figure saved to file, 0-don't save to file
  analyticsoln=1;      %1-want to plot analytic solution of eta
  colorabaropt = 1;     %if 1, colorbar is on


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
j_range= [0 20];
station_num= iter;
plot_type = 'surf';
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum='s';


dothese = [1, 2, 93, 83, 73, 63, 53, 43, 33, 23, 3, 4];
dt_v = [];
error = [];

for i=1:length(dothese)
    
    if dothese(i)==1
        dt_v_temp = 1e-1;
    elseif dothese(i) ==2
        dt_v_temp=1e-2;
    elseif dothese(i) ==953
        dt_v_temp=9.5e-3;
    elseif dothese(i) ==93
        dt_v_temp=9e-3;
    elseif dothese(i) ==853
        dt_v_temp=8.5e-3;        
    elseif dothese(i) ==83
        dt_v_temp=8e-3;
    elseif dothese(i) ==753
        dt_v_temp=7.5e-3;        
    elseif dothese(i) ==73
        dt_v_temp=7e-3;
    elseif dothese(i) ==653
        dt_v_temp=6.5e-3;        
    elseif dothese(i) ==63
        dt_v_temp=6e-3;
    elseif dothese(i) ==553
        dt_v_temp=5.5e-3;        
    elseif dothese(i) ==53
        dt_v_temp=5e-3;
    elseif dothese(i) ==453
        dt_v_temp=4.5e-3;        
    elseif dothese(i) ==43
        dt_v_temp=4e-3;
    elseif dothese(i) ==353
        dt_v_temp=3.5e-3;        
    elseif dothese(i) ==33
        dt_v_temp=3e-3;
    elseif dothese(i) ==253
        dt_v_temp=2.5e-3;         
    elseif dothese(i) ==23
        dt_v_temp=2e-3;
    elseif dothese(i) ==3
        dt_v_temp=1e-3;
    elseif dothese(i) ==54
        dt_v_temp=5e-4;        
    elseif dothese(i) ==4
        dt_v_temp=1e-4;
    elseif dothese(i) ==5
        dt_v_temp=1e-5;
    elseif dothese(i) ==6
        dt_v_temp=1e-6;
    elseif dothese(i) ==7
        dt_v_temp=1e-7;
    elseif dothese(i) ==8
        dt_v_temp=1e-8;
    else
        disp('whoops')
    end
        
        
        
    
    

dt_v=[dt_v, dt_v_temp];
name=['hpe_wind_dt_', num2str(dothese(i)), '.'];
disp(num2str(dt_v_temp))
[error_temp]=geterror(name, dt_v_temp);
error = [error, transpose(error_temp)];
end


figure
loglog(dt_v, error(1, :), 'g.:', 'MarkerSize', 15, 'Linewidth', 4)
hold on
loglog(dt_v, error(2, :), 'r.:', 'MarkerSize', 15, 'Linewidth', 4)
loglog(dt_v, error(3, :), 'b.:', 'MarkerSize', 15, 'Linewidth', 4)
legend('\eta', 'u', 'w')
xlabel('dt', 'fontsize', 18, 'fontweight', 'b')
ylabel('error', 'fontsize', 18, 'fontweight', 'b')
hold off




    function [error]=geterror(file, dt)
        clear eta_a u_a u_a_temp w_a error eta u w x y alpha
        [eta,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'eta',j_range,station_num, procnum);
        
        [u,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'U',j_range,station_num, procnum);
        
        [w,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,'W',j_range,station_num, procnum);
        
        dt_write = 1e-1;   %used for plotting analytic solution
        eta_0_a=0.001;
        k_a=6.2832;
        Re_a=5;
        Fr_a=1;
        [X, Y]=meshgrid(x, y);
        alpha = -k_a*X+(k_a^2*(iter*dt_write)/Re_a)*sqrt((Re_a/k_a/Fr_a)^2 - 1/4);
        
        eta_a=eta_0_a*cos(alpha)*exp(-k_a^2*(iter*dt_write)/2/Re_a);

        u_a = (exp(-k_a^2*(iter*dt_write)/2/Re_a)*eta_0_a*k_a/Re_a)*(sqrt((Re_a/k_a/Fr_a)^2 - 1/4)*cos(alpha) - 0.5*sin(alpha));
        %[u_a, zhold] = meshgrid(u_a_temp, y);
        w_a = (Y+1).*(exp(-k_a^2*(iter*dt_write)/2/Re_a)*(-eta_0_a*(k_a^2)/Re_a)*(sqrt((Re_a/k_a/Fr_a)^2 - 1/4)*sin(alpha) + 0.5*cos(alpha)));
        
  
% min(abs(Y+1))
% max(abs(Y+1))
% min(abs((exp(-k_a^2*(iter*dt_write)/2/Re_a)*(-eta_0_a*(k_a^2)/Re_a))*(sqrt((Re_a/k_a/Fr_a)^2 - 1/4)*sin(alpha) + 0.5*cos(alpha))))
% max(abs((exp(-k_a^2*(iter*dt_write)/2/Re_a)*(-eta_0_a*(k_a^2)/Re_a))*(sqrt((Re_a/k_a/Fr_a)^2 - 1/4)*sin(alpha) + 0.5*cos(alpha))))
% size(X)
% size(Y)
% size((exp(-k_a^2*(iter*dt_write)/2/Re_a)*(-eta_0_a*(k_a^2)/Re_a))*(sqrt((Re_a/k_a/Fr_a)^2 - 1/4)*sin(alpha) + 0.5*cos(alpha)))
        figure(1)
        subplot(4, 2, 1)
        mycontourf(x, y, eta_a, 100)
        caxis([min(min(eta_a)) max(max(eta_a))])
        colorbar
        
        title('anal, eta')
        subplot(4, 2, 2)
        mycontourf(x, y, abs(eta-eta_a), 100)
         colorbar
        title('actual, eta')  
        %caxis([min(min(eta_a)) max(max(eta_a))])
        subplot(4, 2, 3)
        mycontourf(x, y, u_a, 100)
         caxis([min(min(u_a)) max(max(u_a))])
         colorbar
        title('anal, u')
        subplot(4, 2, 4)
        mycontourf(x, y, abs(u-u_a), 100)
        %caxis([min(min(u_a)) max(max(u_a))])
         colorbar
        title('actual, u')
         subplot(4, 2, 5)
        mycontourf(x, y, w_a, 100)
         colorbar
         caxis([min(min(w_a)) max(max(w_a))])
        title('anal, w')
        subplot(4, 2, 6)
        mycontourf(x, y, abs(w-w_a), 100)
         colorbar
         %caxis([min(min(w_a)) max(max(w_a))])
        title('actual, w')
        subplot(4, 2, 7)
        plot(x, eta(1, :), x, eta_a(1, :))
        
        legend('actual', 'anal')
        
        

        error(1) = sqrt(sum(sum((eta-eta_a).^2))/length(eta_a(:)))/max(eta_a(:));
        error(2) = sqrt(sum(sum((u-u_a).^2))/length(u_a(:)))/max(u_a(:));
        error(3) = sqrt(sum(sum((w-w_a).^2))/length(w_a(:)))/max(w_a(:))
        dt
        pause
        
%          error(1) = max(abs(transpose(eta(1, :))-eta_a))/max(abs(eta_a));
%          error(2) = max(max(abs(u-u_a)))/max(max(abs(u_a)));
%          error(3) = max(max(abs(w-w_a)))/max(max(abs(w_a)));
     
    end

end
