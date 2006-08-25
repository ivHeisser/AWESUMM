function  manual_spectra(fname,fig,thelegend,last,minspec_x, maxspec_x ,minspec, maxspec,maxw,plotDir, plotfilename,lspec,station)
    global lw
    f = load(fname  );
    
    figure(fig)
    loglog( f(:,1), f(:,2), lspec ,'LineWidth',lw);hold on

    set(gca,'FontSize',24); %24 good for including in 2 col tex output
    set(gca,'FontName','Times')

     add2legend( thelegend);
                  if( last == 1 )
                    y = ( 1:maxw).^(-5/3) * exp(6) ;
                    loglog(1:maxw, y , 'k--','LineWidth',lw);hold off
                    add2legend( 'K^{-{5/3}}');
                    grid on;
                    axis([ minspec_x maxspec_x minspec maxspec ])
                    title( plotfilename );
                    xlabel('wavenumber')
                    ylabel('energy density');
                    set(gcf,'Position',[0 0   600 600])
                    %set(gcf,'PaperPositionMode','auto') %print to match screen size
                    %%eval(['print -depsc2 -loose '  plotDir '/' plotfilename  '.spectra.st' num2str(station,'%1.1d') '.eps']);
                    %eval(['!gv ' plotDir plotfilename  '.spectra.st' num2str(station,'%1.1d') '.eps'])
                    %%legend off; title('');
                    %%eval(['print -depsc2 -loose '  plotDir '/' plotfilename  '.spectra.st'   num2str(station,'%1.1d')  '.notitle.eps']);
                end