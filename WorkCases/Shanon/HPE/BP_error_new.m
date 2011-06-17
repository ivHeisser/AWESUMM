function BP_error_new(iter)
close all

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
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
procnum='p';
slice=50;

eta_temp=[5, 1, 6, 2, 3];
%eta_temp=[1, 2, 3, 4];
file_nobp='hpe_slip.';
file_bp_beg='hpe_slip_eta';
file_bp_end='.';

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

uvar_bp = zeros(ny_end, nx_end, length(eta_temp));
%uvar_nobp = zeros(nx_end, nx_end);
uvar_anal = zeros(ny_end, nx_end);
x=zeros(nx_end);
y=zeros(ny_end);
z=0;

%get bp data
for i=1:length(eta_temp)
    eta_v(i) = geteta(eta_temp(i));
    j_range= [0 jmax_find(i)];
    file_bp = [file_bp_beg, num2str(eta_temp(i)),file_bp_end];    
    [uvar_bp(1:ny_find(i), 1:nx_find(i), i),x,y,z]=getvar(file_bp, j_range);
end

%get no bp data
j_range= [0 max(jmax_find)];
[uvar_nobp,x_nobp,y_nobp,z_nobp]=getvar(file_nobp, j_range);

%get bp data for no bp
for i=1:length(eta_temp)
    indbp=find(y==0);
    uvar_bp2(:,:,i) = uvar_bp(indbp:end, 1:nx_find(i), i);
end


    %Analytic solution
    ind_a = find(y==0);
    for j=1:ind_a
        uvar_anal(j, :) = 0.5*exp(y(j));
    end
    for j=ind_a:length(y)
        uvar_anal(j, :) = (1+y(j))/2;
    end

%     %Plotting
%     figure  %Error vs. z analytical
%     for i=1:length(eta_temp)
%         semilogy(y, abs(uvar_anal(:, slice)-uvar_bp(:, slice, i)),'Linewidth', 2)
%         legendtext(i, :) = ['\eta_{pen}=', num2str(eta_v(i), '%10.0e')];
%         hold all
%     end
%     legendtextfinal=cellstr(legendtext);
%     legend(legendtextfinal)
%     title('Error wrt z, Analytical', 'fontsize', 20, 'fontweight', 'b')
%     xlabel('z', 'fontsize', 20, 'fontweight', 'b')
%     ylabel('Error', 'fontsize', 20, 'fontweight', 'b')
%     set(gca,  'FontSize',20)
%     hold off
    
    figure  %Error vs. z numerical
    for i=1:length(eta_temp)
        plot(y_nobp, abs(uvar_nobp(:, slice)-uvar_bp2(:, slice, i)),'Linewidth', 2)
        legendtext(i, :) = ['\eta_{pen}=', num2str(eta_v(i), '%10.0e')];
        hold all
    end
    legendtextfinal=cellstr(legendtext);
    legend(legendtextfinal)
    title('Error wrt z', 'fontsize', 20)
    xlabel('z', 'fontsize', 20)
    ylabel('Error', 'fontsize', 20)
    set(gca,  'FontSize',20)
   
    hold off
    
%     figure  %velocity profiles, analytical
%     for i=1:length(eta_temp)
%         plot(y, uvar_bp(:, slice, i), 'Linewidth', 2)
%         legendtext(i, :) = ['\eta_{pen}=', num2str(eta_v(i), '%10.0e')];
%         hold all
%         %legend(legendtext(i, :))
%     end
%     legendtextfinal=cellstr(legendtext);
%     plot(y, uvar_anal(:, slice), 'Linewidth', 2)
%     title('Velocity Profiles with Analytical', 'fontsize', 20, 'fontweight', 'b')
%     xlabel('z', 'fontsize', 20, 'fontweight', 'b')
%     ylabel('U(z)', 'fontsize', 20, 'fontweight', 'b')
%     legend(legendtextfinal,'Anal')
    
        figure  %velocity profiles, numerical
    for i=1:length(eta_temp)
        plot(y_nobp, uvar_bp2(:, slice, i), 'Linewidth', 2)
        legendtext(i, :) = ['\eta_{pen}=', num2str(eta_v(i), '%10.0e')];
        hold all
        %legend(legendtext(i, :))
    end
    legendtextfinal=cellstr(legendtext);
    plot(y_nobp, uvar_nobp(:, slice), 'Linewidth', 2)
    title('Velocity Profiles with Numerica-No BP', 'fontsize', 20, 'fontweight', 'b')
    xlabel('z', 'fontsize', 20, 'fontweight', 'b')
    ylabel('U(z)', 'fontsize', 20, 'fontweight', 'b')
    legend(legendtextfinal,'Num-NoBP')

    
    
    error=zeros(size(eta_v));
    for  i=1:length(eta_temp)       
        %error(i)=sqrt(sum(sum((uvar_nobp_temp-uvar_bp_temp).^2)))/length(uvar_nobp_temp(:))/max(max(uvar_nobp_temp(:, :)));
        error1(i) = max(max(abs(uvar_anal(:, :)-uvar_bp(:, :, i))))/max(max(abs(uvar_anal)));
        error2(i) = max(max(abs(uvar_nobp(:, :)-uvar_bp2(:, :, i))))/max(max(abs(uvar_nobp)));
        %maxerr1=max(abs(eta_temp(1:ind)-eta_temp(ind:ind1)))/max(abs(eta_temp(1:ind)))
        l2errtemp = abs(uvar_anal-uvar_bp(:, :, i));
        l2errtemp2 = abs(uvar_nobp-uvar_bp2(:, :, i));
        l2err1(i)=sqrt(sum((l2errtemp(:).^2)/length(l2errtemp(:))))/abs(max(uvar_anal(:)));
        l2err2(i)=sqrt(sum((l2errtemp2(:).^2)/length(l2errtemp2(:))))/abs(max(uvar_nobp(:)));
    end
    
%     figure
%     loglog(eta_v, error1, 'r', 'Linewidth', 2)
%     hold all
%     loglog(eta_v, l2err1, 'b', 'Linewidth', 2)
%     title('Error Convergence, Analytical', 'fontsize', 20, 'fontweight', 'b')
%     xlabel('\eta_{pen}', 'fontsize', 20, 'fontweight', 'b')
%     ylabel('Error', 'fontsize', 20, 'fontweight', 'b')
%     legend('max', 'L2')
%     hold off
%     
figure
    %loglog(eta_v, error2, 'r', 'Linewidth', 2)
    %hold all
    
    slope_max = polyfit(log(eta_v), log(l2err2), 1);
    fitfunc=exp(slope_max(2))*eta_v.^(slope_max(1));
    loglog(eta_v, l2err2, 'ko', 'Linewidth', 2, 'MarkerEdgeColor','k', 'MarkerFaceColor','r')
    hold on
    loglog(eta_v, fitfunc, '--k', 'Linewidth', 2)
    %title('Error Convergence, Numerical', 'fontsize', 20, 'fontweight', 'b')
    xlabel('\eta_{pen}', 'fontsize', 20)
    ylabel('L_{2} Error', 'fontsize', 20)
    %legend('max', 'L2')
    axis([1e-3 5e-1 1e-6, 3e-5])
    grid on
    
    function [jmax1, nx, ny, nz]=getjmax(file)
        var='U';
        m=5;
        j_range1=[0 10];
        [uvar,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,var,j_range1,station_num, procnum);
        jmax1=log(nx/m)/log(2) + 1;
        jmax1=8;
        j_range1=[0 jmax1];
        [uvar,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,var,j_range1,station_num, procnum);
    end

    function [eta_out]=geteta(eta_in)
        eta_str=['1e-', num2str(eta_in)];
        if eta_in==5
            eta_str=['5e-1'];
        elseif eta_in==6
            eta_str=['5e-2'];
        elseif eta_in==7
            eta_str=['5e-3'];
        end
        eta_out=str2num(eta_str);
    end

    function [uvar,x,y,z]=getvar(file, j_range1)
        var='U';
        [uvar,x,y,z,nx,ny,nz,dim,time] ...
            =  inter3d(file,eps,bounds,var,j_range1,station_num, procnum);
      
    end


end