clc
s = 0;
for i = 1:100
	s = s + log10(i);
end
floor(10^(s - floor(s)))