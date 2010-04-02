function showme_LST_old(myfilegen,ndt,toff,Amp0,stp)
%myfilegen is filegen from .inp
%ndt is number of data items per time step
close all

myfilenam=['../stats/', myfilegen, '_LST.txt'];

mydata=textread(myfilenam,'%f');

%ndt=mydata(1);
myn=mydata(2);

ICiters=0;
readn=0;
while readn<1.0
    ICiters=ICiters+1;
    readn=mydata(3+2*ndt*ICiters);
end

startind=2+ndt*(2*ICiters-1);
inds=startind:ndt*stp:length(mydata);

for i=1:ndt-1
    figure(i)
    plot(mydata(inds),mydata(inds+i),'b')
end
for i=3:5
    Ampuse=mydata(inds(1)+i);
    if Amp0>0.0
        if i==3
            Ampuse=Amp0;
        elseif i==4
            Ampuse=-Amp0;
        else
            Ampuse=2*Amp0;
        end
    end
    figure(i)
    hold on
    plot(mydata(inds),Ampuse/2.0*exp(myn*(mydata(inds)-toff)),'k')
    hold off
end
end
