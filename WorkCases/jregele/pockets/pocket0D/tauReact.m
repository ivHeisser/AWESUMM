function out = tauReact(fileName)

% Read in input file
M = csvread(fileName);
t = M(:,1);
Y = M(:,2);


% Find half-reaction time
k=0;
yDelay=0.9;
y1=1.2;
y2=Y(1);
while y2>yDelay
    k=k+1;
    
    y1=Y(k);
    y2=Y(k+1);
    t1=t(k);
    t2=t(k+1);
end
t1;
t2;
tDelay = t1*(yDelay-y2)/(y1-y2) + t2*(yDelay-y1)/(y2-y1)

% Time for second half of reaction to occur
yErr=1E-1;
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
out = tDone - tDelay;

