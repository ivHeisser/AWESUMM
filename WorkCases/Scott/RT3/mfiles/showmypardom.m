function showmypardom(filebase,num,np)

close all
cmap=colormap(jet(np));
flipxy=1;

for i=1:np
   file=['../stats/', filebase, '.pardom',num2str(num),'.p',num2str(i-1),'.txt'];
   M=importdata(file,' ',0);
   xstm=M(:,1);
   ystm=M(:,2);
   if flipxy==1
      t_o=xstm;
      xstm=ystm;
      ystm=t_o;
   end         
   if i==1
      xmax=max(xstm);
      xmin=min(xstm);
      ymax=max(ystm);
      ymin=min(ystm);
   else
      xmax=max(xmax,max(xstm));
      xmin=min(xmin,min(xstm));
      ymax=max(ymax,max(ystm));
      ymin=min(ymin,min(ystm));
   end 
    plot(xstm,ystm,'o','MarkerFaceColor',cmap(i,:),'MarkerEdgeColor',cmap(i,:),'MarkerSize',1)
    hold on
end
hold off
                
                
                minlen=min((xmax-xmin),(ymax-ymin));
                yasp=(ymax-ymin)/minlen;
                xasp=(xmax-xmin)/minlen;
        set(gca,'PlotBoxAspectRatio',[xasp,yasp,1])
        set(gca,'xlim',[xmin,xmax],'ylim',[ymin,ymax]);
        set(gca,'FontSize',16)
        mypos=get(gca,'Position');
        title('Domains','FontSize',18)
        set(gca,'FontSize',16)
        set(gca,'Position',mypos);     
