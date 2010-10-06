function allPDF_plotmany(file,p,params,sizes)

for i=1:length(p)
   allPDF_gen(file,p(i),params(i,:),sizes(i),101)
end

figure(1)
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

figure(2)
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off