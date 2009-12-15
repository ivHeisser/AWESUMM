function geterror(file, which)
%close all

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

% 
% %To get path
% 
% local_dir = pwd
% if isunix
%     pl = '/'
% else
%     pl = '\';
% end
% global POSTPROCESS_DIR
% POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl 'post_process']
% 
% path(path,POSTPROCESS_DIR)
% path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
% clear pl
% cd(local_dir)
% 
% %Parameters for inter3d
% global mrkcl mrksz
% mrkcl = [0,0,0];
% mrksz = 1;
% eps=0.0 ;
% bounds=[0];
% station_num= iter;
% plot_type = 'surf';
% x0=[0 0 0 2];
% n0=[[0 1 1]' [0 1 -1]'];
% procnum='s';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




file_aaa=file;

j_max_touse=4;


%filevar=[filek; fileq; filem; filer; filej];
%por=[1e-2, 5e-3, 1e-3, 5e-4, 1e-4];

if which==1
plotsolutions(file_aaa)
else
ploterrors
end
    function plotsolutions(filetest)

        [x44, eta44, ux, mask]=getdatdata(filetest);
        subplot(2, 2, 1)
        plot(x44, eta44)
        title('\eta', 'fontsize', 18, 'fontweight', 'b')
        ylabel('\eta', 'fontsize', 18)
        xlabel('x', 'fontsize', 18)
        subplot(2, 2, 2)
        plot(x44, ux)
        title('Ux', 'fontsize', 18, 'fontweight', 'b')
        ylabel('Ux', 'fontsize', 18)
        xlabel('x', 'fontsize', 18)
        subplot(2, 2, 3)
        plot(x44, mask)
        title('Mask', 'fontsize', 18, 'fontweight', 'b')
        ylabel('Mask', 'fontsize', 18)
        xlabel('x', 'fontsize', 18)
    end


    function [xtemp, etatemp, uxtemp, masktemp]=getdatdata(filetemp)
        %type 'results/cshallow_water_2d_1d.0100.dat'
        %'results/cshallow_water_2d_1d.0100.dat'
        n=1001;
        M = importdata(filetemp, '	', 4);
        xtemp1=M.data(:,1);
        etatemp1=M.data(:,2);
        uxtemp1=M.data(:,3);
        masktemp1=M.data(:,5);
        xtemp=[xtemp1(1):(xtemp1(end)-xtemp1(1))/(n-1):xtemp1(end)];
        etatemp = interp1(xtemp1,etatemp1,xtemp);
        uxtemp = interp1(xtemp1,uxtemp1,xtemp);
        masktemp = interp1(xtemp1,masktemp1,xtemp);
    end


    function ploterrors
%         file1=['shallow_water_2d_casea.'];
%         file2=['shallow_water_2d_caseb.'];
%         file3=['shallow_water_2d_case8.'];
%         filec=['shallow_water_2d_casec.'];
%         file4=['shallow_water_2d_case4.'];
%         file5=['shallow_water_2d_case6.'];
%         file6=['shallow_water_2d_case7.'];
%         filed=['shallow_water_2d_cased.'];
%         filef=['shallow_water_2d_casef.'];
%         fileg=['shallow_water_2d_caseg.'];
%         fileh=['shallow_water_2d_caseh.'];
%         filei=['shallow_water_2d_casei.'];
%         filej=['shallow_water_2d_casej.'];
%         filek=['shallow_water_2d_casek.'];
%         filem=['shallow_water_2d_casem.'];
%         filen=['shallow_water_2d_casen.'];
%         filep=['shallow_water_2d_casep.'];
%         filer=['shallow_water_2d_caser.'];
%         fileq=['shallow_water_2d_caseq.'];
        file1=['results/cshallow_water_2d_1d_case1.0750.dat'];
        filea=['results/cshallow_water_2d_1d_casea.0750.dat'];
        fileb=['results/cshallow_water_2d_1d_caseb.0750.dat'];
        file2=['results/cshallow_water_2d_1d_case2.0750.dat'];
        filee=['results/cshallow_water_2d_1d_casee.0750.dat'];
        filef=['results/cshallow_water_2d_1d_casef.0750.dat'];
        filed=['results/cshallow_water_2d_1d_cased.0750.dat'];
        
        
        filevar=[file2; filee; filef; file1; filea];
        por=[1e00, 5e-1, 1e-1, 5e-2, 1e-2];
        %, 1e-2, 1e-3, 5e-4];
        
        amperr=zeros(size(por));
        pherr=zeros(size(por));
        maxerr=zeros(size(por));
        l2err=zeros(size(por));
        
        
        for j=1:length(por)
            [amperr(j), pherr(j), maxerr(j), l2err(j), eta(j,:), eta_ex, x, ind05, ind10]=getinfo(filevar(j,:), por(j));
        end
        
        
        figure
        loglog(por, amperr, '--ko', 'Linewidth', 2, 'MarkerEdgeColor','k', 'MarkerFaceColor','r')
        title('Amplitude Error', 'fontsize', 18, 'fontweight', 'b')
        xlabel('Penalization Parameter, \eta_{pen}', 'fontsize', 18)
        ylabel('Amplitude Error (L_{\infty})', 'fontsize', 18)
        set(gca,  'FontSize',16)
        %  figure
        % loglog(por, pherr)
        % title('Phase Error', 'fontsize', 14, 'fontweight', 'b')
        % xlabel('Porosity Parameter, \phi', 'fontsize', 14, 'fontweight', 'b')
        % ylabel('Phase Error (L_{\infty})', 'fontsize', 14, 'fontweight', 'b')
        figure
        loglog(por, maxerr, '--ko', 'Linewidth', 2, 'MarkerEdgeColor','k', 'MarkerFaceColor','g')
        title('Max Error', 'fontsize', 18, 'fontweight', 'b')
        xlabel('Penalization Parameter, \eta_{pen}', 'fontsize', 18)
        ylabel('Max Error (L_{\infty})', 'fontsize', 18)
        set(gca,  'FontSize',16)
        
        figure
        loglog(por, l2err, '--ko', 'Linewidth', 2, 'MarkerEdgeColor','k', 'MarkerFaceColor','b')
        title('L_2 Error', 'fontsize', 18, 'fontweight', 'b')
        xlabel('Penalization Parameter, \eta_{pen}', 'fontsize', 18)
        ylabel('L_2 Error)', 'fontsize', 18)
        set(gca,  'FontSize',16)
        figure
        
        plot(x(ind05:ind10), eta_ex(1:ind05),'--', 'Color', [0.5, 0.5, 0.5], 'Linewidth', 2)
        %legendnames=['Exact']
        legendnames(1,:)=['Exact               '];
        hold on
        hold all
        for k=1:length(por)
            plot(x(ind05:ind10), eta(k,:), 'Linewidth', 2)
            legendnames(k+1,:)=['\eta_{pen} = ', num2str(por(k), '%10.1e\n')];
        end
        legend(legendnames)
        title('Sea Surface Height varying \eta_{pen}', 'fontsize', 18, 'fontweight', 'b')
        ylabel('Sea Surface Height, \eta', 'fontsize', 18, 'fontweight', 'b')
        xlabel('x', 'fontsize', 18, 'fontweight', 'b')
        set(gca,  'FontSize',16)
        hold off
        
    end

function [amperr1, pherr1, maxerr1, l2err1, eta_temp1, eta_ex1, x1, ind051, ind101]=getinfo(file11, por1)
%[eta1,x1,y1,z1]=getvar(file11, [0 j_max_touse], 'eta');
[x1, eta1, ux1, mask1]=getdatdata(file11);
ind051=find(x1==0.5);
ind101=find(x1==1.0);

for i=1:ind051
   eta_ex1(i)=eta1(ind051-i+1);
end
[amperr1, pherr1, maxerr1, l2err1]=amperror(x1,eta1, eta_ex1, ind051, ind101);
eta_temp1=eta1(ind051:ind101);

end

    function [amperr1, pherr1, maxerr1, l2err1]=amperror(x,eta_num, eta_temp, ind05_temp, ind10_temp)
       ind=find(x(:)==0.5);
       amp_ex=max(eta_num(1:ind));
       amp_bp=max(eta_num(ind:end));
       inda=find(eta_num(:)==amp_bp);
       indb=find(eta_num(:)==amp_ex);
       pherr1=abs(x(inda(end))-x(indb(end))-0.5)
      
       amperr1=abs(amp_ex-amp_bp)/abs(amp_ex)
       maxerr1=max(abs(eta_temp(1:ind05_temp)-eta_num(ind05_temp:ind10_temp)))/max(abs(eta_temp(1:ind05_temp)))
       l2err1=sqrt(sum(((eta_temp(1:ind05_temp)-eta_num(ind05_temp:ind10_temp)).^2)/length(eta_temp(1:ind05_temp))))/abs(max(eta_temp(1:ind05_temp)))
        
    end
  

    function [uvar,x,y,z]=getvar(file, j_range1, var)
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


