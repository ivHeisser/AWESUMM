function dy = fun(t,y)
global B;
global Eact;
global gamma;
global q;
global To;

dy = -B*y*exp(-Eact/ (To+(gamma-1)*q*(1-y)) );
%dy=-t*y;
