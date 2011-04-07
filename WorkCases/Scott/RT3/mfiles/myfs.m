
c=zeros(1,201);
for n=-100:100
c(n+101)=1/(2*(1-1i*n*pi))*(exp(2)*(1-exp(-(1-1i*n*pi))) + exp(1-1i*n*pi)-1);
end
m=zeros(length(x),201);
for n=-100:100
m(:,n+101)=exp(1i*n*pi*x);
end


f=zeros(length(x),1);
for n=-100:100
f=f+c(n+101)*m(:,n+101);
end
plot(x,f)

