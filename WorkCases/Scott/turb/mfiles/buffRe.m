function buffRe
close all
L=1;

d=zeros(1,5);
df=d;
d(1)=1;
d(2:4)=0.25;
df(1)=0.5;
df(2:4)=0.25;

d(1)=0.5;
d(2)=-0.3;
d(3)=0.3;
d(4)=0.3;

df(1)=0.25;
df(2)=0.3;
df(3)=0.2;
df(4)=0.3;

buffBeta    = 1;   % bufBeta: polynomial exponent for buff/convect BC
buffOff     = 0.50;   % buffOff: x-offset used in tanh for buff BC
buffFac     = 10.0;   % buffFac: multiplication factor in tanh for buff BC
polybuff = 1;

if d(1)<0
    d(1)=L*df(1);
else
    df(1)=d(1)/L;
end

if any(d(2:4)<0)
    df(2)=max(0,min(1,df(2)));
    df(3)=max(0,min(1-df(2),df(3)));
    df(4)=max(0,min(1-sum(df(2:3)),df(4)));
    df(5)=max(0,1-sum(df(2:4)));
    d(2:5)=df(2:5)*d(1);
else
    d(2)=min(d(2),d(1));
    d(3)=min(d(3),d(1)-d(2));
    d(4)=min(d(4),d(1)-sum(d(2:3)));
    d(5)=max(0,d(1)-sum(d(2:4)));
    df(2:5)=d(2:5)/d(1);
end

x=-L:0.01:L;
n=length(x);
bigU=zeros(n,2);
bigU2=zeros(n,2);

buffsize=d(2);
botbnd=-L+d(1);
topbnd= L-d(1);
if buffsize>0.0
    botx=min(botbnd,max(botbnd-d(2),x));
    topx=max(topbnd,min(topbnd+d(2),x));
    if polybuff==1
        bigU(:,1)=((botbnd-botx)/buffsize).^buffBeta;
        bigU(:,2)=((topx-topbnd)/buffsize).^buffBeta;
    else
        bigU(:,1)=(tanh(((botbnd-botx)/buffsize - buffOff)*buffFac) + 1.0)/2.0;
        bigU(:,2)=(tanh(((topx-topbnd)/buffsize - buffOff)*buffFac) + 1.0)/2.0;
    end
    bigU(:,1)=(bigU(:,1)-min(bigU(:,1)))/(max(bigU(:,1))-min(bigU(:,1)));
    bigU(:,2)=(bigU(:,2)-min(bigU(:,2)))/(max(bigU(:,2))-min(bigU(:,2)));
elseif botbnd>-L
    bigU(:,1)=(sign(botbnd-x) + 1.0)/2.0;
    bigU(:,2)=(sign(x-topbnd) + 1.0)/2.0; 
end

figure
plot(x,(bigU(:,1)+bigU(:,2)),'LineWidth',2)


buffsize=d(4);
botbnd=-L+(d(1)-d(2)-d(3));
topbnd= L-(d(1)-d(2)-d(3));
if buffsize>0.0
    botx=min(botbnd,max(botbnd-d(4),x));
    topx=max(topbnd,min(topbnd+d(4),x));
    if polybuff==1
        bigU2(:,1)=((d(4)-(botbnd-botx))/buffsize).^buffBeta - 1.0;
        bigU2(:,2)=((d(4)-(topx-topbnd))/buffsize).^buffBeta - 1.0;
    else
        bigU2(:,1)=(tanh(-((botbnd-botx)/buffsize - buffOff)*buffFac) - 1.0)/2.0;
        bigU2(:,2)=(tanh(-((topx-topbnd)/buffsize - buffOff)*buffFac) - 1.0)/2.0;
    end
    bigU2(:,1)=(bigU2(:,1)-min(bigU2(:,1)))/(max(bigU2(:,1))-min(bigU2(:,1)))-1.0;
    bigU2(:,2)=(bigU2(:,2)-min(bigU2(:,2)))/(max(bigU2(:,2))-min(bigU2(:,2)))-1.0;
elseif botbnd>-L
    bigU2(:,1)=-(sign(botbnd-x) + 1.0)/2.0;
    bigU2(:,2)=-(sign(x-topbnd) + 1.0)/2.0; 
end

figure
plot(x,bigU2(:,1)+bigU2(:,2),'LineWidth',2)

figure
plot(x,bigU2(:,1)+bigU2(:,2)+bigU(:,1)+bigU(:,2),'LineWidth',2)
