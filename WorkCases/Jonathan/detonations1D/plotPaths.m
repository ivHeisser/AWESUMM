function output = plotPaths(filename)

fid = fopen(filename, 'r');
  if (fid == -1) 
    error('read error: cannot open file for reading');
  end
  
[A,count]=fscanf(fid, '%e  %e\n', [2 inf]) ;

fclose(fid);

x = A(1,:);
t = A(2,:);

tMax = max(t)


plot(x,t,'.k','markersize',5)
xlabel('x', 'fontsize',12)
ylabel('t','fontsize',12)
name = ['x-t Diagram, (',filename,')'];
title(name,'fontsize',12)

xMin = min(x);
xMax = max(x);
yMin = min(t);
yMax = max(t);
axis([xMin xMax yMin yMax]);
