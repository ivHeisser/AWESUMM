function showme_PDFread(filebase,PDFtype,iter)

filename = strcat('../stats/',filebase,'_PDF',num2str(PDFtype),'_',num2str(iter),'.p0.txt')

mydata=textread(filename,'%f');

Nbins=length(mydata)/8

binvals=zeros(Nbins,4);
bins   =zeros(Nbins,4);
for i=1:4
   j=i+4;
   binvals(:,i) = mydata( 1+(i-1)*Nbins : i*Nbins );
   bins(:,i)    = mydata( 1+(j-1)*Nbins : j*Nbins );
end

for i=1:4
   figure(i)
   plot(binvals(:,i),bins(:,i))
end
for i=1:4
   figure(i+4)
   semilogy(binvals(:,i),bins(:,i))
end

end
