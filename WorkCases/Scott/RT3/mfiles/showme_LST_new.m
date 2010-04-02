function [outt, outdt, outw, outb, outs, outdw, outdb, outds, outa] = showme_LST(myfilegen,toff,Amp0,stp,At,Re,xthresh,avgnum,avgnumd,insm)
%myfilegen is filegen from .inp
%ndt is number of data items per time step
close all

myfilenam=['../stats/', myfilegen, '_LST.txt'];

mydata=textread(myfilenam,'%f');

ndt=mydata(1);
myn=mydata(2);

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
plot(myt, myw, myt, myb, myt, mys)
%pause
figure

mytp=myt;
mywp=myw;
mybp=myb;
mysp=mys;
j=1;
for i=1:length(myt)-1
    if myw(i+1)>mywp(j) && myb(i+1)>mybp(j) && mys(i+1)>mysp(j) 
        j=j+1;
        mytp(j)=myt(i+1);
        mywp(j)=myw(i+1);
        mybp(j)=myb(i+1);
        mysp(j)=mys(i+1);    
    end
end
myt=mytp(1:j);
myw=mywp(1:j);
mys=mysp(1:j);
myb=mybp(1:j);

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
plot(myt2, myw2, myt2, myb2, myt2, mys2)
%pause
figure

dt=min(myt2(2:end)-myt2(1:end-1));

uset=min(myt2):dt:max(myt2);
usew = spline(myt2,myw2,uset);
useb = spline(myt2,myb2,uset);
uses = spline(myt2,mys2,uset);

plot(uset, usew, uset, useb, uset, uses)
%pause
%hold on
for i=1:4
    jstop=10;
    for j=1:jstop
        usew =  usew(1:end-6)/64 - usew(2:end-5)*3/32 + usew(3:end-4)*15/64 + usew(4:end-3)*11/16 + usew(5:end-2)*15/64 - usew(6:end-1)*3/32 + usew(7:end)/64;
        useb =  useb(1:end-6)/64 - useb(2:end-5)*3/32 + useb(3:end-4)*15/64 + useb(4:end-3)*11/16 + useb(5:end-2)*15/64 - useb(6:end-1)*3/32 + useb(7:end)/64;
        uses =  uses(1:end-6)/64 - uses(2:end-5)*3/32 + uses(3:end-4)*15/64 + uses(4:end-3)*11/16 + uses(5:end-2)*15/64 - uses(6:end-1)*3/32 + uses(7:end)/64;
        uset = uset(4:end-3);        
        
        %usew =  -usew(1:end-4)/16 + usew(2:end-3)/4 + usew(3:end-2)*5/8 + usew(4:end-1)/4 - usew(5:end)/16;
        %useb =  -useb(1:end-4)/16 + useb(2:end-3)/4 + useb(3:end-2)*5/8 + useb(4:end-1)/4 - useb(5:end)/16;
        %uses =  -uses(1:end-4)/16 + uses(2:end-3)/4 + uses(3:end-2)*5/8 + uses(4:end-1)/4 - uses(5:end)/16;
        %uset = uset(3:end-2);
        
        %usew =  usew(1:end-2)/4 + usew(2:end-1)/2 + usew(3:end)/4;
        %useb =  useb(1:end-2)/4 + useb(2:end-1)/2 + useb(3:end)/4;
        %uses =  uses(1:end-2)/4 + uses(2:end-1)/2 + uses(3:end)/4;
        %uset = uset(2:end-1);
        
        %usew =  usew(1:end-2)/3 + usew(2:end-1)/3 + usew(3:end)/3;
        %useb =  useb(1:end-2)/3 + useb(2:end-1)/3 + useb(3:end)/3;
        %uses =  uses(1:end-2)/3 + uses(2:end-1)/3 + uses(3:end)/3;
        %uset = uset(2:end-1);
        j
    end
    
    uset = uset(1:2:end);
    usew = usew(1:2:end);
    useb = useb(1:2:end);
    uses = uses(1:2:end);
    i
    size(uset)
%    figure
%    plot(uset, usew, uset, useb, uset, uses)
end

plot(uset, usew, uset, useb, uset, uses)
%pause
%hold off
figure 

dt=min(uset(2:end)-uset(1:end-1));

usedw = (usew(3:end) - usew(1:end-2))/(2*dt);
usedb = (useb(3:end) - useb(1:end-2))/(2*dt);
useds = (uses(3:end) - uses(1:end-2))/(2*dt);
usedt = uset(2:end-1);

%usedw = (usew(1:end-4)/6 - 4/3*usew(2:end-3) + 4/3*usew(4:end-1) - usew(5:end)/6)/(2*dt);
%usedb = (useb(1:end-4)/6 - 4/3*useb(2:end-3) + 4/3*useb(4:end-1) - useb(5:end)/6)/(2*dt);
%useds = (uses(1:end-4)/6 - 4/3*uses(2:end-3) + 4/3*uses(4:end-1) - uses(5:end)/6)/(2*dt);
%usedt = uset(3:end-2);

plot(usedt, usedw, usedt, usedb, usedt, useds)
pause

floor(length(myt)/avgnum)
smootht=zeros(1,floor(length(myt2)/avgnum)-1);
smoothw=zeros(1,floor(length(myt2)/avgnum)-1);
smoothb=zeros(1,floor(length(myt2)/avgnum)-1);
smooths=zeros(1,floor(length(myt2)/avgnum)-1);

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
        stopit=i
        abs(smoothb(i-1))
        abs(smooths(i-1))
        abs(smootht(i-1))
    end
end
if foundit==0
    stopit=length(smootht);
end
smootht=smootht(1:stopit);
smoothw=smoothw(1:stopit);
smoothb=smoothb(1:stopit);
smooths=smooths(1:stopit);

%smoothdw = (smoothw(3:end) - smoothw(1:end-2))./(smootht(3:end) - smootht(1:end-2));
%smoothdb = (smoothb(3:end) - smoothb(1:end-2))./(smootht(3:end) - smootht(1:end-2));
%smoothds = (smooths(3:end) - smooths(1:end-2))./(smootht(3:end) - smootht(1:end-2));

hi=smootht(3:end)-smootht(2:end-1);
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

%for i=2:ndt-1
%    figure(i-1)
%    plot(mydata(inds),mydata(inds+i),'b')
%end

%toff=mydata(inds(end));

%Re=2000;
Fr=1.0;
Sc=1.0;
%At=0.1;
At=At/(1.0-2.0*0.01);

vb=sqrt(2*At/(1+At)/6/pi)
vs=sqrt(2*At/(1-At)/6/pi)

myk=2.0*pi;
myc=1/1.35;

myd0=mydata(inds(1)+6) - 2*Amp0
%myd0=0.2
myt0=(myd0)^2/4.0*Re*Sc/pi

%psis=1.0+myk*2.0/sqrt(Re*Sc)*sqrt(myt0+mydata(inds(1):ndt*stp:end))*myc;
%myns=sqrt(At*myk/Fr^2./psis + myk^4/Re^2) - myk^2/Re*(1.0+1.0/Sc);

psi = 1.0+myk*myd0*myc/sqrt(pi);
myn = sqrt(At*myk/Fr^2/psi + myk^4/Re^2) - myk^2/Re*(1.0+1.0/Sc);

for i=4:6
%    Ampuse=mydata(inds(end)+i);
    Ampuse=mydata(inds(1)+i);
    if Amp0>0.0
        if i==4
            Ampuse=Amp0;
        elseif i==5
            Ampuse=-Amp0;
        else
            Ampuse=2*Amp0;
        end
    end
%    figure(i-1)
    hold on
    %plot(mydata(inds),mydata(inds(1)+i)+Ampuse/2.0*(exp(myns(:).*(mydata(inds)-toff))+exp(-myns(:).*(mydata(inds)-toff))),'k')
    %plot(mydata(inds),Ampuse/2.0*(exp(myn*(mydata(inds)-toff))+exp(-myn*(mydata(inds)-toff))) + mydata(inds(1)+i) - Ampuse,'k')
%    plot(mydata(inds),2.0*sqrt(pi/Re/Sc*(mydata(inds) + myt0)) + Ampuse/2.0*(exp(myn*mydata(inds))+exp(-myn*mydata(inds))) ,'k')
    hold off
end
%figure(ndt-1)
%plot(mydata(inds),mydata(inds+3)./mydata(inds+2),'b')

smd0=smoothw(1) - 2*Amp0
%smd0=0.2
smt0d=(smd0)^2/4.0*Re*Sc/pi
smt0d=smt0d*insm
smd0=smd0-sqrt(smt0d*4.0/Re/Sc*pi)
%smt0v=(smd0/2)^2/4.0*Re/pi
%smpsis=1.0+myk*2.0/sqrt(Re*Sc)*sqrt(smt0+smootht(:))*myc;
%smmyns=sqrt(At*myk/Fr^2./smpsis + myk^4/Re^2) - myk^2/Re*(1.0+1.0/Sc);
%figure(ndt)

outt=smootht;
outdt=smoothdt;
outw=smoothw;
outdw=smoothdw;
outdb=smoothdb;
outds=smoothds;
outb=smoothb;
outs=smooths;

outa=smd0 + 2.0*sqrt(pi*(smootht+smt0d)/Re/Sc) + Ampuse/2.0*(exp(myn*smootht)+exp(-myn*smootht)); 
semilogy(smootht,smoothw,'g','LineWidth',2)
hold on
semilogy(smootht,smoothb,'b','LineWidth',2)
semilogy(smootht,smooths,'r','LineWidth',2)
hold off
figure
plot(smootht,smoothw,'g','LineWidth',2)
hold on
plot(smootht,smoothb,'b','LineWidth',2)
plot(smootht,smooths,'r','LineWidth',2)
hold off
figure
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
%semilogy(smootht,smoothw,'b','LineWidth',2)
lims=get(gca,'ylim')
%    hold on
    %plot(smootht,smoothw(1)+Ampuse/2.0*(exp(smmyns(:).*(smootht(:)))+exp(-smmyns(:).*(smootht(:)))),'k')
    %    plot(mydata(inds),Ampuse/2.0*(exp(myn*(mydata(inds)-toff))+exp(-myn*(mydata(inds)-toff))) + mydata(inds(1)+i) - Ampuse,'k')
%    plot(smootht,outa ,'k','LineWidth',2)
%    hold off
set(gca,'ylim',lims)
end
