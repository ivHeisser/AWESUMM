function showme_statread(filebase)
close all

filename = strcat('../stats/',filebase,'.stats.p0.txt')

% 1:  time 
% 2:  eps
% 3:  nwlt 
% 4:  nper 
% 5:  comp 
% 6:  npermax 
% 7:  compmax 
% 8:  cpu 
% 9:  denscl 
% 10: velscl 
% 11: prsscl 
% 12: spcscl 
% 13: vonscl 
% 14: tmpscl 
% 15: sonscl 
% 16: Ma   
% 17: CFL  
% 18: dt  
% 19: layertop  
% 20: layerbot
% 21: layerwid
% 22: VolXtop
% 23: VolXbot  
% 24: VolXmix 
% 25: diffpts
% ..: ydiff 
% ..: zdiff
% ..: difflayer 

M=importdata(filename,' ',0);
format long

iter=0;
M.data(:,1)
pause
while M.data(iter+1,1)<1.0e-10
    iter=iter+1
end

diffpts=M.data(1,25);

for i=2:25+diffpts*5
    set(gca,'FontSize',16)
    xstr='time';
    switch i
        case 2
            varstr='eps';
        case 3
            varstr='nwlt';
        case 4
            varstr = 'nper'; 
        case 5
            varstr = 'comp'; 
        case 6
            varstr = 'npermax'; 
        case 7
            varstr = 'compmax'; 
        case 8
            varstr = 'cpu'; 
        case 9
            varstr = 'denscl'; 
        case 10
            varstr = 'velscl'; 
        case 11
            varstr = 'prsscl'; 
        case 12
            varstr = 'spcscl'; 
        case 13
            varstr = 'vonscl'; 
        case 14
            varstr = 'tmpscl'; 
        case 15
            varstr = 'sonscl'; 
        case 16
            varstr = 'Ma'; 
        case 17
            varstr = 'CFL'; 
        case 18
            varstr = 'dt'; 
        case 19
            varstr = 'layertop'; 
        case 20
            varstr = 'layerbot'; 
        case 21
            varstr = 'layerwid'; 
        case 22
            varstr = 'VolXtop'; 
        case 23
            varstr = 'VolXbot'; 
        case 24
            varstr = 'VolXmix'; 
        case 25
            varstr = 'diffpts'; 
        otherwise
            varstr = 'time';
    end
    if i>25
        if mod(i,5)==0
            varstr=['difflayer at y=',num2str(M.data(1,i-4)),' and z=', num2str(M.data(1,i-3))];
        end
        if mod(i,5)==4
            varstr=['diffbot at y=',num2str(M.data(1,i-3)),' and z=', num2str(M.data(1,i-2))];
        end
        if mod(i,5)==3
            varstr=['difftop at y=',num2str(M.data(1,i-2)),' and z=', num2str(M.data(1,i-1))];
        end
    end
    if i<=25 || mod(i-1,5)>1 
        %if (i<8 || i>12) && i~=35
        mytime=M.data(iter:end,1);
        myvar=M.data(iter:end,i);
        if i>25
            if mod(i,5)==4
                fac=-1;
            else
                fac=1;
            end
            mytime=mytime(fac*myvar>0);
            myvar=myvar(fac*myvar>0);
        end
        plot(mytime,myvar)
        %if i>25
        %    hold on
        %end 
        %else
        %    plot(M.data(iter+1:end,1),M.data(iter+1:end,i))        
        %end
        display(['For i=',num2str(i),'   ',varstr])
        xlabel(xstr)
        ylabel(varstr)
        set(gca,'FontSize',16)
        pause
    end
end
%hold off
end

