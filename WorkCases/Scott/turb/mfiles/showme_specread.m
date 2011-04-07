function showme_specread(filebase,station_num,type,iter)
close all

if type==0
    type=1:16;
end

for i=1:length(type)
    switch type(i)
        case 1
            varstr = 'rho';
        case 2
            varstr = 'rhoY';
        case 3
            varstr = 'Y';
        case 4
            varstr = 'X';
        case 5
            varstr = 'u';
        case 6
            varstr = 'v';
        case 7
            varstr = 'w';
        case 8
            varstr = 'E';
        case 9
            varstr = 'rhou';
        case 10
            varstr = 'rhov';
        case 11
            varstr = 'rhow';
        case 12
            varstr = 'rhoE';
        case 13
            varstr = 'e';
        case 14
            varstr = 'rhoe';
        case 15
            varstr = 'P';
        case 16
            varstr = 'T';
        otherwise
            varstr = 'E';
    end    
    %figure
    filename = strcat('../stats/',filebase,'.',station_num,'.',num2str(iter),'.Espec_',num2str(type(i)),'.p0.txt')
    mydata=textread(filename,'%f');
    Nbins=length(mydata)/2;
    %plot(mydata(1:Nbins)/(2*pi),mydata(Nbins+1:2*Nbins))
    loglog(mydata(2:Nbins)/2/pi,mydata(Nbins+2:2*Nbins)*2*pi)
    sum(mydata(Nbins+1:2*Nbins)*2*pi)
    set(gca,'FontSize',16)
    title(varstr)
    pause
end

% tke tkeF uprime skew.u kurt.u duprime skew.du kurt.du dduprime skew.dd  kurt.ddu   vis ediss Ydiff Ydiss eta  lambda  ldiss int.length veldermicro kts lett  ret rei
filename = strcat('../stats/',filebase,'.',station_num,'.',num2str(iter),'.trbstats.p0.txt')
M=importdata(filename,' ',1);
format long

display(['Time:        ',num2str(M.data(1,1),'%10.5e')])
display(['real TKE:    ',num2str(M.data(1,2),'%10.5e')])
display(['R zerod TKE: ',num2str(M.data(1,3),'%10.5e')])
display(['Fourier TKE: ',num2str(M.data(1,4),'%10.5e')])
display(['F factd TKE: ',num2str(M.data(1,5),'%10.5e')])
display(['F zerod TKE: ',num2str(M.data(1,6),'%10.5e')])
display(['spectra TKE: ',num2str(M.data(1,7),'%10.5e')])
display(['u'':          ',num2str(M.data(1,8),'%10.5e')])
display(['skew_u:      ',num2str(M.data(1,9),'%10.5e')])
display(['kurt_u:      ',num2str(M.data(1,10),'%10.5e')])
display(['du'':         ',num2str(M.data(1,11),'%10.5e')])
display(['skew_du:     ',num2str(M.data(1,12),'%10.5e')])
display(['kurt_du:     ',num2str(M.data(1,13),'%10.5e')])
display(['ddu'':        ',num2str(M.data(1,14),'%10.5e')])
display(['skew_ddu:    ',num2str(M.data(1,15),'%10.5e')])
display(['kurt_ddu:    ',num2str(M.data(1,16),'%10.5e')])
display(['viscosity:   ',num2str(M.data(1,17),'%10.5e')])
display(['dissipation: ',num2str(M.data(1,18),'%10.5e')])
display(['Y diffusion: ',num2str(M.data(1,19),'%10.5e')])
display(['Y diss:      ',num2str(M.data(1,20),'%10.5e')])
display(['eta:         ',num2str(M.data(1,21),'%10.5e')])
display(['lambda:      ',num2str(M.data(1,22),'%10.5e')])
display(['diss length: ',num2str(M.data(1,23),'%10.5e')])
display(['int length:  ',num2str(M.data(1,24),'%10.5e')])
display(['vel derv sc: ',num2str(M.data(1,25),'%10.5e')])
display(['Kol time sc: ',num2str(M.data(1,26),'%10.5e')])
display(['lrg eddy tm: ',num2str(M.data(1,27),'%10.5e')])
display(['Taylor Re:   ',num2str(M.data(1,28),'%10.5e')])
display(['integral Re: ',num2str(M.data(1,29),'%10.5e')])


end

