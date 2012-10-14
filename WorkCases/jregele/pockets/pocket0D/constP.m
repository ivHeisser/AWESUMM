function dy = constP(t,y)
global B;
global Eact;
global gamma;
global q;
global To;

dy = -B*y*exp(-Eact/ To );
%dy=-t*y;
