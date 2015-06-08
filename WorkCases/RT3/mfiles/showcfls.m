function showcfls(L)

gamma=1.4;
d=2;
%L=8;
Pr=1;
Mx=64;
cflmax=0.5;
jmin=2;
jmax=6;
cflfac = 1;%2*pi;
delp = 0.01;
Rep = 5000;

As=[.01 0.1 .25 .5 .75 .9];
Ms=[.1 .2 .5 .8 1];
[MM,AA]=meshgrid(Ms,As);
AA = AA/(1-2*delp);
Res = Rep*sqrt((1+AA)./AA);
rhos=(1+AA).*exp(-L*MM.^2.*(1+AA));
delts=cflmax/(Mx*2^(jmax-1))./sqrt(gamma./MM.^2./(1-AA));

normcfls = 2*d*delts./rhos./Res/Pr*gamma.*(1+AA)*(Mx*2^(jmin-1))^2 / cflfac;

format short e
display(delts)
display(normcfls)
display(normcfls>1)
end