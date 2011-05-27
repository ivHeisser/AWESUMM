function showme_PDFread(filebase,PDFtypes,iter,myNbins)
%PDFtype:  1-rho
%          2-rhoY
%          3-Y
%          4-X
%PDFtype:  5-u
%          6-v
%          7-w
%          8-KE
%PDFtype:  9-rhou
%          10-rhov
%          11-rhow
%          12-rhoKE
%PDFtype:  13-e
%          14-rhoe
%          15-P
%          16-T
close all

filename = strcat('../stats/',filebase,'.',num2str(iter),'.PDF.p0.txt')

for piter=1:length(PDFtypes)
    PDFtype=PDFtypes(piter);
    switch PDFtype
        case 1
            display('Showing PDF for rho')
        case 2
            display('Showing PDF for rhoY')
        case 3
            display('Showing PDF for Y')
        case 4
            display('Showing PDF for X')
        case 5
            display('Showing PDF for u')
        case 6
            display('Showing PDF for v')
        case 7
            display('Showing PDF for w')
        case 8
            display('Showing PDF for KE')
        case 9
            display('Showing PDF for rhou')
        case 10
            display('Showing PDF for rhov')
        case 11
            display('Showing PDF for rhow')
        case 12
            display('Showing PDF for rhoKE')
        case 13
            display('Showing PDF for e')
        case 14
            display('Showing PDF for rhoe')
        case 15
            display('Showing PDF for P')
        case 16
            display('Showing PDF for T')
    end
    
    mydata=textread(filename,'%f');
    
    Nbins=length(mydata)/128;
    if myNbins<=0 || myNbins>Nbins
        myNbins=Nbins;
    end
    shift=(PDFtype-1)*Nbins*8;
    
    binvals=zeros(Nbins,4);
    bins   =zeros(Nbins,4);
    mybinvals=zeros(myNbins,4);
    mybins   =zeros(myNbins,4);
    for i=1:4
        j=i+4;
        binvals(:,i) = mydata( shift+1+(i-1)*Nbins : shift+i*Nbins );
        bins(:,i)    = mydata( shift+1+(j-1)*Nbins : shift+j*Nbins );
        
        olddelspot=binvals(2,i)-binvals(1,i);
        
        minspot = binvals(1,i) - olddelspot/2.0;
        maxspot = binvals(end,i) + olddelspot/2.0;
        delspot = (maxspot - minspot)/myNbins;
        mybinvals(:,i) = minspot + ((1:myNbins)-1)*delspot+delspot/2.0;
        sumbins=0;
        for k=1:myNbins
            curnum = sum(binvals(:,i)>=(mybinvals(k,i)-delspot/2.0) & binvals(:,i)<(mybinvals(k,i)+delspot/2.0));
            mybins(k,i) = sum(bins(binvals(:,i)>=(mybinvals(k,i)-delspot/2.0) & binvals(:,i)<(mybinvals(k,i)+delspot/2.0),i))/curnum*olddelspot/delspot;
            sumbins = sumbins + curnum;
        end
        if sumbins~=Nbins
            display(strcat('incorrect number of bins: ', num2str(sumbins), ' for i=',num2str(i)))
        end
    end
    for i=1:4
        figure(i+(piter-1)*8)
        plot(mybinvals(:,i),mybins(:,i))
    end
    for i=1:4
        figure(i+4+(piter-1)*8)
        semilogy(mybinvals(:,i),mybins(:,i))
    end
    %pause
end
end
