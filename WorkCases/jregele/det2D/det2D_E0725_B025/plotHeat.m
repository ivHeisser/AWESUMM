function output = plotHeat(filename)

  fid = fopen(filename, 'r');
  if (fid == -1) 
    error('read error: cannot open file for reading');
  end
  
[A,count]=fscanf(fid, '%e  %e\n', [2 inf]) ;
size(A)
fclose(fid);

t = A(1,:);
tMax = max(t)
qChem = A(2,:)
qMax=max(qChem)

figure(1)
plot(t,qChem)