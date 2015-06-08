function plotstat

[timeout, varsout, breaks] = showme_statread_new('rt_LST_6',2,5,4,22,10000);

%size(timeout)
%size(varsout)
%breaks

plot(timeout(breaks(2):breaks(2+1)-1),varsout(breaks(2):breaks(2+1)-1),timeout(breaks(4):breaks(4+1)-1),varsout(breaks(4):breaks(4+1)-1),'LineWidth',2)
%plot(timeout(breaks(1):breaks(1+1)-1),varsout(breaks(1):breaks(1+1)-1),'LineWidth',2)
