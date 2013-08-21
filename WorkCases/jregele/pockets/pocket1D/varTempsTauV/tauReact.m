function out = tauReact(t,Y)

% Find half-reaction time
k=0;
yHalf=0.5;
y1=1.2;
y2=Y(1);
while y2>yHalf
    k=k+1;
    
    y1=Y(k);
    y2=Y(k+1);
    t1=t(k);
    t2=t(k+1);
end
t1;
t2;
tHalf = t1*(yHalf-y2)/(y1-y2) + t2*(yHalf-y1)/(y2-y1);

% Time for second half of reaction to occur
yErr=1E-2;
while y2>yErr
    k=k+1;
    
    y1=Y(k);
    y2=Y(k+1);
    t1=t(k);
    t2=t(k+1);
end
t1;
t2;
tDone = t1*(yErr-y2)/(y1-y2) + t2*(yErr-y1)/(y2-y1);

% Reaction time
out = tDone - tHalf;

