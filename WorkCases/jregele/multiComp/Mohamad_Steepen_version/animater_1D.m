%function animater_1D(i)
%%% video maker for 1D data
%% read in the data:
clear;close all;format long;clc
I=10;
%mov(1:I) = struct('cdata',[], 'colormap',[]);

for i = 1:I
    
    if (i < 10)
        filename1 = ['results/Colonius_Shock_bubble1D_no_steepen.000' num2str(i) '.dat'];
        filename2 = ['results/Colonius_Shock_bubble1D_steepen.000' num2str(i) '.dat'];
    elseif (i < 100)
        filename1 = ['results/Colonius_Shock_bubble1D_no_steepen.00' num2str(i) '.dat'];
        filename2 = ['results/Colonius_Shock_bubble1D_steepen.00' num2str(i) '.dat'];
    elseif (i < 1000)
        filename1 = ['results/Colonius_Shock_bubble1D_no_steepen.0' num2str(i) '.dat'];
        filename2 = ['results/Colonius_Shock_bubble1D_steepen.0' num2str(i) '.dat'];
    end
    
    [xu,rhou,uu,au,pu] = importfile_1D(filename1);
    [xs,rhos,us,as,ps] = importfile_1D(filename2);
    
    %% make plot
    figure('units','normalized','outerposition',[0 0 0.4 0.8]);
    %%%%%%%%%%%%%%%%%% PLOT 1
    subplot(2,2,1);
    plot(xu,rhou,'^r'); hold on;
    plot(xs,rhos,'ok');
    xlim([-5 25]);
    ylim([0 8]);
    
    set(gcf,'color','white');
    set(gca,'color','white');
    set(gcf,'InvertHardCopy','off');
    set(gca,'XMinorTick','on','YMinorTick','on');
    axis square;
    h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
    set(h1,'Interpreter','latex');
    h1 = ylabel('$\rho$','Interpreter','TeX','fontsize',18);
    set(h1,'Interpreter','latex');
    
         h1=legend('Not steepened', ...
        'Steepened', ...
        'Location','northwest');
    
    set(h1,'Interpreter','latex');
    legend boxoff ;
    %%%%%%%%%%%%%%%%% PLOT 2
    subplot(2,2,2);
    plot(xu,au,'^r'); hold on;
    plot(xs,as,'ok');
    xlim([-5 25]);
    ylim([0 1]);
   
    set(gcf,'color','white');
    set(gca,'color','white');
    set(gcf,'InvertHardCopy','off');
    set(gca,'XMinorTick','on','YMinorTick','on');
    axis square;
    h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
    set(h1,'Interpreter','latex');
    h1 = ylabel('$\alpha$','Interpreter','TeX','fontsize',18);
    set(h1,'Interpreter','latex');
    
    %%%%%%%%%%%%%%%% PLOT 3
    subplot(2,2,3);
    plot(xu,uu,'^r'); hold on;
    plot(xs,us,'ok');
     xlim([-5 25]);
    ylim([-4 2]);
   

    set(gcf,'color','white');
    set(gca,'color','white');
    set(gcf,'InvertHardCopy','off');
    set(gca,'XMinorTick','on','YMinorTick','on');
    axis square;
    h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
    set(h1,'Interpreter','latex');
    h1 = ylabel('u','Interpreter','TeX','fontsize',18);
    set(h1,'Interpreter','latex');
    
    %%%%%%%%%%%%%%%%% PLOT 4
    subplot(2,2,4);
    plot(xu,pu,'^r'); hold on;
    plot(xs,ps,'ok'); hold off;
    xlim([-5 25]);
    ylim([-2 6]);
    
    
    set(gcf,'color','white');
    set(gca,'color','white');
    set(gcf,'InvertHardCopy','off');
    set(gca,'XMinorTick','on','YMinorTick','on');
    
    
    axis square;
    h1 = xlabel('Position','Interpreter','TeX','fontsize',16);
    set(h1,'Interpreter','latex');
    
    h1 = ylabel('$P$','Interpreter','TeX','fontsize',18);
    set(h1,'Interpreter','latex');
    
    
     if (i < 10)
        filename = ['images_results/compare.000' num2str(i)];% '.pdf'];
    elseif (i < 100)
        filename = ['images_results/compare.00' num2str(i)]; %'.dat'];
    elseif (i < 1000)
        filename = ['images_results/compare.0' num2str(i)];  %'.dat']; 
    end

    %export_fig([filename '.pdf'],'-r600');
%     drawnow;
%     mov(i) = getframe(gcf);
    print([filename '.png'],'-dpng');%,'-r900') 
    close all;
end  
   

% movie2avi(mov, 'compare.avi');