function [tDelay, tReact] = tau(t,Y)

% Find Ignition delay time from maximum heat release time
% Find heat release rate assuming qdot ~ Ydot
dYdt = gradient(Y,t);


% ---------- Find ignition Delay time --------------------
% Ignition delay time corresponds to time with minimum dYdt
minVal = min(dYdt);
idx = find(dYdt==minVal);
tDelay = t(idx)


% ---------- Find reaction time ------------------------
% Create line at maximum to estimate reaction time
slope = (Y(idx+1)-Y(idx))./(t(idx+1)-t(idx));
y1=Y(idx);
t1=t(idx);
y = y1 + slope.*(t-t1);

% % Search for ignition delay time
% k=1;
% yHalf=0.5;
% y1=Y(1);
% y2=Y(2);
% while y2>yHalf
%     k=k+1;
%     
%     y1=Y(k);
%     y2=Y(k+1);
%     t1=t(k);
%     t2=t(k+1);
% end
% tHalf = t1*(yHalf-y2)/(y1-y2) + t2*(yHalf-y1)/(y2-y1);
% 
% % Create line at half time
% slope = (Y(k+1)-Y(k-1))./(t(k+1)-t(k-1));
% y1=Y(k);
% t1=t(k);
% y = y1 + slope.*(t-t1);

% figure(3)
% plot(t,Y,'-b',t,y,'--k')


% Find time when reaction completes
yReact=0;
k=1;
y1=y(1);
y2=y(2);
while y2>yReact
    k=k+1;
    
    y1=y(k);
    y2=y(k+1);
    t1=t(k);
    t2=t(k+1);
end
tReact = t1*(yReact-y2)/(y1-y2) + t2*(yReact-y1)/(y2-y1);

% Reaction time is difference between the two times
tReact = (tReact - tDelay);


