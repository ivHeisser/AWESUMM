function [outt, outdt, outw, outb, outs, outdw, outdb, outds] = showme_LST(myfilegen,stp,At,xthresh,avgnum,avgnumd,plotem)
%myfilegen is filegen from .inp
%ndt is number of data items per time step
close all

myfilenam=['../stats/', myfilegen, '_LST.txt'];
mydata=textread(myfilenam,'%f');
ndt=mydata(1);
%myn=mydata(2);

ICiters=0;
readn=0;
while readn<1.0
    ICiters=ICiters+1;
    readn=mydata(3+2*ndt*ICiters);
end

startind=2+ndt*(2*ICiters-1);
inds=startind:ndt*stp:length(mydata);

myt=mydata(inds(1:end-1));
myw=mydata(inds(1:end-1)+6);
myb=mydata(inds(1:end-1)+4);
mys=-mydata(inds(1:end-1)+5);

tch=myt(2:end)<myt(1:end-1);
itoss=find(tch);
length(myt);
itoss=[0; itoss; length(myt)];
tkeep=[myt([0>1; tch]); (myt(end)+1.0)];

myt2=myt;
myw2=myw;
myb2=myb;
mys2=mys;
j=1;
for i=1:length(itoss)-1
    uset=myt(itoss(i)+1:itoss(i+1));
    usew=myw(itoss(i)+1:itoss(i+1));
    useb=myb(itoss(i)+1:itoss(i+1));
    uses=mys(itoss(i)+1:itoss(i+1));

    usew=usew(uset<tkeep(i));
    useb=useb(uset<tkeep(i));
    uses=uses(uset<tkeep(i));
    uset=uset(uset<tkeep(i));
    
    myt2(j:j+length(uset)-1)=uset;
    myw2(j:j+length(uset)-1)=usew;
    myb2(j:j+length(uset)-1)=useb;
    mys2(j:j+length(uset)-1)=uses;
    
    j=j+length(uset);
end
 
j=j-1;

myt2=myt2(1:j);
myw2=myw2(1:j);
myb2=myb2(1:j);
mys2=mys2(1:j);

hi=(myt2(3:end)  -myt2(2:end-1));
hm=(myt2(2:end-1)-myt2(1:end-2));

Dfac=0.8;
alph=000.0;
delx=min(min(hi),min(hm));
delt=delx^2*Dfac/2.0;
tstop=4*alph*delx^2;
curt=0.0;
while curt<tstop
    myw2(2:end-1) = myw2(2:end-1) + delt*(2.0./(hm.*(hm+hi)).*myw2(1:end-2) - 2.0./hm./hi.*myw2(2:end-1) + 2.0./(hi.*(hm+hi)).*myw2(3:end));
    myb2(2:end-1) = myb2(2:end-1) + delt*(2.0./(hm.*(hm+hi)).*myb2(1:end-2) - 2.0./hm./hi.*myb2(2:end-1) + 2.0./(hi.*(hm+hi)).*myb2(3:end));
    mys2(2:end-1) = mys2(2:end-1) + delt*(2.0./(hm.*(hm+hi)).*mys2(1:end-2) - 2.0./hm./hi.*mys2(2:end-1) + 2.0./(hi.*(hm+hi)).*mys2(3:end));
    curt = curt + delt;
end

smootht=zeros(1,floor(length(myt2)/avgnum)-1);
smoothw=smootht;
smoothb=smootht;
smooths=smootht;
for i=1:floor(length(myt2)/avgnum)-1
    itst=avgnum*(i-1)+1;
    smootht(i)=sum(myt2(itst:itst+avgnum-1))/avgnum;
    smoothw(i)=sum(myw2(itst:itst+avgnum-1))/avgnum;
    smoothb(i)=sum(myb2(itst:itst+avgnum-1))/avgnum;
    smooths(i)=sum(mys2(itst:itst+avgnum-1))/avgnum;
end

foundit=0;
for i=1:length(smootht)
    if ((abs(smoothb(i))>xthresh || abs(smooths(i))>xthresh) && foundit==0)
        foundit=1;
        stopit=i;
    end
end
if foundit==0
    stopit=length(smootht);
end
smootht=smootht(1:stopit);
smoothw=smoothw(1:stopit);
smoothb=smoothb(1:stopit);
smooths=smooths(1:stopit);

hi=smootht(3:end)  -smootht(2:end-1);
hm=smootht(2:end-1)-smootht(1:end-2);

smootdw = - hi./(hm.*(hm+hi)).*smoothw(1:end-2) + (1./hm-1./hi).*smoothw(2:end-1) + hm./(hi.*(hm+hi)).*smoothw(3:end);
smootdb = - hi./(hm.*(hm+hi)).*smoothb(1:end-2) + (1./hm-1./hi).*smoothb(2:end-1) + hm./(hi.*(hm+hi)).*smoothb(3:end);
smootds = - hi./(hm.*(hm+hi)).*smooths(1:end-2) + (1./hm-1./hi).*smooths(2:end-1) + hm./(hi.*(hm+hi)).*smooths(3:end);

smoothdt=zeros(1,floor(length(smootdw)/avgnumd)-1);
smoothdw=smoothdt;
smoothdb=smoothdt;
smoothds=smoothdt;

for i=1:floor(length(smootdw)/avgnumd)-1
    itst=avgnumd*(i-1)+1;
    smoothdt(i)=sum(smootht(itst:itst+avgnumd-1))/avgnumd;
    smoothdw(i)=sum(smootdw(itst:itst+avgnumd-1))/avgnumd;
    smoothdb(i)=sum(smootdb(itst:itst+avgnumd-1))/avgnumd;
    smoothds(i)=sum(smootds(itst:itst+avgnumd-1))/avgnumd;
end

At=At/(1.0-2.0*0.01);
vb=sqrt(2*At/(1+At)/6/pi);
vs=sqrt(2*At/(1-At)/6/pi);

outt=smootht;
outdt=smoothdt;
outw=smoothw;
outdw=smoothdw;
outdb=smoothdb;
outds=smoothds;
outb=smoothb;
outs=smooths;

if plotem==1
    figure(1)
    semilogy(smootht,smoothw,'g','LineWidth',2)
    hold on
    semilogy(smootht,smoothb,'b','LineWidth',2)
    semilogy(smootht,smooths,'r','LineWidth',2)
    hold off
    figure(2)
    plot(smootht,smoothw,'g','LineWidth',2)
    hold on
    plot(smootht,smoothb,'b','LineWidth',2)
    plot(smootht,smooths,'r','LineWidth',2)
    hold off
    figure(3)
    plot(smoothdt, smoothdw,'g','LineWidth',2)
    hold on
    plot(smoothdt, smoothdb,'b','LineWidth',2)
    hold on
    plot(smoothdt, smoothds,'r','LineWidth',2)
    hold on
    plot(smoothdt, ones(size(smoothdt))*vb, 'k--','LineWidth',2)
    hold on
    plot(smoothdt, ones(size(smoothdt))*vs, 'k:','LineWidth',2)
    hold off
end
end
