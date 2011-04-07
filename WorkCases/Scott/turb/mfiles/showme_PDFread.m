function showme_PDFread(filebase,PDFtype,iter,myNbins)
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

filename = strcat('../stats/',filebase,'.',num2str(iter),'.PDF_',num2str(PDFtype),'.p0.txt')

mydata=textread(filename,'%f');

Nbins=length(mydata)/8;
if myNbins<=0 || myNbins>Nbins
   myNbins=Nbins;
end

binvals=zeros(Nbins,4);
bins   =zeros(Nbins,4);
mybinvals=zeros(myNbins,4);
mybins   =zeros(myNbins,4);
for i=1:4
   j=i+4;
   binvals(:,i) = mydata( 1+(i-1)*Nbins : i*Nbins );
   bins(:,i)    = mydata( 1+(j-1)*Nbins : j*Nbins );
   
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
   figure(i)
   plot(mybinvals(:,i),mybins(:,i))
end
for i=1:4
   figure(i+4)
   semilogy(mybinvals(:,i),mybins(:,i))
end

end
