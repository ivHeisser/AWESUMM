function findwidth

delta=1e-5;
jmax=15;
numberofpoints=10*2^(jmax-1)
dx=(1.5-0)/(numberofpoints-1);
x=[0:dx:1.25];
y = (tanh((x-1)/delta)+1)/2.0;


eps=1e-3;
ind1=find(y>=(1-eps));
ind2=find(y<=eps);

delta
width=abs(x(ind1(1))-x(ind2(end)))
dx
width/dx

plot(x, y)
hold on
plot(x(ind1(1)), y(ind1(1)),  'MarkerSize', 5)


end
