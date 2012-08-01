function read1d(fname,station,var,plotstr)

string = sprintf('%4.4i',station);
file = ['./results/' fname '.' string '.dat']
% file = fname
fid = fopen(file);


C = textscan(fid,'%f %f %f %f %f %f %f %f','commentStyle','#');
status = feof(fid);


    plot(C{1},C{var},plotstr,'LineWidth',2)
    

    %xlim([-1 0])


fclose(fid);
format long
disp('u')
d = C{var}(numel(C{var}(:)))
disp('du/dx')

du=(C{var}(numel(C{var}(:))) - C{var}(numel(C{var}(:))-1)) ...
    /(C{1}(numel(C{var}(:))) - C{1}(numel(C{var}(:))-1))

disp('G')
d+du

%L2 error norm for variable

%filter results to the physical domain
%----------------------------
%initialize
% j=1;
% for i = 1:numel(C{1})
%     if C{1}(i)>=-0.5 && C{1}(i)<=0
%         filt(i) = 1;
%         x_phys(j) = C{1}(i);
%         y_phys(j) = C{var}(i);
%         j=j+1;
%     end
% end
%    
% %pressure
% y_exact = 1/1.4+1e-3*exp(-log(2)*(x_phys+0.25+(station-50)/100).^2/0.004  );
% %plot(x_phys,y_phys,plotstr,x_phys,y_exact,'r--')
% L2_rel = sqrt( sum((y_exact-y_phys).^2)/sum(y_exact.^2)      )
% Linf_rel = max(abs(y_phys-y_exact))/max(abs(y_exact))
    


%--------------------------


%find amplitude error for case
% string = sprintf('%4.4i',50);
% file = ['./results/' fname '.' string '.dat']
% % file = fname
% fid = fopen(file);
% 
% 
% C = textscan(fid,'%f %f %f %f %f %f %f %f','commentStyle','#');
% format long
% errorp=(1e-3-(max(C{5})-1/1.4))/1e-3
% error_rho=(1e-3-(max(C{2})-1))/1e-3
% 
% 
% fclose(fid);

%additional plot elements

%obstacle boundary
%hold on
%plot([0 0],[0.7 0.72],'k','LineWidth',3)
%hold off
%axis([-0.5 0.1 1/1.4-2e-4 1/1.4+2.1e-3])
end

