function dy = constP(t,y)
global B;
global Eact;
global gamma;
global q;
global To;

dy = -B*y*exp(-Eact/ (To+(gamma-1)/gamma*q*(1-y)) );
%dy=-t*y;
