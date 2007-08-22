threshm = 100;
x= -1:0.1:1;
t=.1;
D=3;
Re=1;
Sc=1;
c2=D/Re/Sc;
u=zeros(length(x),length(x));
%u=erf((1/2-x)/sqrt(4*c2*t))-erf((-x)/sqrt(4*c2*t));
for m=-threshm:threshm
    u(:,1)=u(:,1)+erf(((4*m+1)*1/2-x')/sqrt(4*c2*t))-erf(((4*m-1)*1/2-x')/sqrt(4*c2*t));
end
for i=2:length(x)
    u(:,i) = u(:,1);
end
surf(x,x,u)
view(0,90)
