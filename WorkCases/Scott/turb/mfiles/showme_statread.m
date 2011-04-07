function showme_statread(filebase,types)
close all

filename = strcat('../stats/',filebase,'.stats.p0.txt');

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
% 13: Re 
% 14: Ret  
% 15: Rei  
% 16: Rek   
% 17: lambda  
% 18: ldiss  
% 19: eta  
% 20: etamax  
% 21: etamin  
% 22: delta  
% 23: deltaeta  
% 24: uprime  
% 25: ueta  
% 26: diss  
% 27: KE
% 28: nuave 
% 29: Smodavg 
% 30: Sbar 
% 31: bDave 
% 32: Ymodavg 
% 33: dissY 
% 34: Cf0 
% 35: teta 
% 36: teddy 
% 37: Ma 
% 38: CFL 
% 39: dt 


M=importdata(filename,' ',1);
format long

iter=0;
while M.data(iter+1,1)<1.0e-10
    iter=iter+1;
end
if types==0
    types=2:39;
end
for ind=1:length(types)
    i=types(ind);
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
            varstr = 'Re'; 
        case 14
            varstr = 'Ret'; 
        case 15
            varstr = 'Rei'; 
        case 16
            varstr = 'Rek'; 
        case 17
            varstr = 'lambda'; 
        case 18
            varstr = 'ldiss'; 
        case 19
            varstr = 'eta'; 
        case 20
            varstr = 'etamax'; 
        case 21
            varstr = 'etamin'; 
        case 22
            varstr = 'delta'; 
        case 23
            varstr = 'deltaeta'; 
        case 24
            varstr = 'uprime'; 
        case 25
            varstr = 'ueta'; 
        case 26
            varstr = 'diss'; 
        case 27
            varstr = 'KE'; 
        case 28
            varstr = 'nuave'; 
        case 29
            varstr = 'Smodavg'; 
        case 30
            varstr = 'Sbar'; 
        case 31
            varstr = 'bDave'; 
        case 32
            varstr = 'Ymodavg'; 
        case 33
            varstr = 'dissY'; 
        case 34
            varstr = 'Cf0'; 
        case 35
            varstr = 'teta'; 
        case 36
            varstr = 'teddy'; 
        case 37
            varstr = 'Ma'; 
        case 38
            varstr = 'CFL'; 
        case 39
            varstr = 'dt'; 
        otherwise
            varstr = 'time';
    end
    if (i<8 || i>12) && i~=38
        plot(M.data(iter:end,1),M.data(iter:end,i))
    else
        plot(M.data(iter+1:end,1),M.data(iter+1:end,i))        
    end
    display(['For i=',num2str(i),'   ',varstr])
    xlabel(xstr)
    ylabel(varstr)
    set(gca,'FontSize',16)
    pause
end

end

