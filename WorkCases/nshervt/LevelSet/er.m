close all
clear all
clc
format longE
ex=7.068583470577035E-002


%bilinear
%no IC iterations
%nx=10
a(1)=7.038764648437365E-002 ;
%nx=100
a(2)= 7.064527587890486E-002 ;
%nx=1000
a(3)= 7.067056359374869E-002;
%nx=10000
a(4)= 7.067309316987173E-002;
er1=ex-a

% 
% % with IC iterations
% % nx=10
% b(1)=  7.036743164062370E-002;
% % nx=100
% b(2)=  7.064651061035025E-002;
% % nx=1000
% b(3)=  7.064651061035025E-002;
% % nx=10000
% b(4)=  7.064904146660021E-002;
% 
% er2=ex-b
% 
% %bicubic
% %with IC iterations
% %nx=10
% c(1)=7.037578124999866E-002;
% % nx=100
% c(2)=7.063344580077988E-002;
% % nx=100
% c(3)=7.065871297119009E-002;
% % nx=100
% c(4)=7.065871297119009E-002;
% 
% er3=ex-c
% 
% %bicubic
% %no IC iterations
% %nx=10
% d(1)=7.039951171874867E-002;
% % nx=100
% d(2)=7.065689062499862E-002;
% % nx=100
% d(3)=7.068233017089713E-002;
% % nx=100
% d(4)=7.068233017089713E-002;
% 
% er4=ex-d
% 
% % modified m vector

%bilinear
%new m vector 1st term
%nx=10
e(1)=7.028041992187370E-002;
%nx=100
e(2)=7.053164648437367E-002;
%nx=1000
e(3)=7.055681537109244E-002;
%nx=10000
e(4)=7.055934322719598E-002;

er5=ex-e

%new m vector 2nd term
%nx=10
f(1)=7.006816406249872E-002;
%nx=100
f(2)=7.035421289062371E-002;
%nx=1000
f(3)=7.037980888183457E-002;
%nx=10000
f(4)=7.038231702582871E-002;

er6=ex-f


%new m vector 2nd term only
%nx=10
g(1)=7.038720703124866E-002;
%nx=100
g(2)=7.064651513671735E-002;
%nx=1000
g(3)=7.067193314941272E-002;
%nx=10000
g(4)=7.067446616337757E-002;

er7=ex-g

%new m vector 2nd term, eps1
%nx=10
h(1)=7.038544921874866E-002;
%nx=100
h(2)=7.064494628906115E-002;
%nx=1000
h(3)=7.067020618652212E-002;
%nx=10000
h(4)=7.067273147358265E-002;

er8=ex-h

x=[10, 100, 1000, 10000]
loglog(x,er1,'-*b')
hold on;
% loglog(x,er2,'--*k')
% hold on;
% loglog(x,er3,':*k')
% hold on;
% loglog(x,er4,'-.*b')
% hold on;
loglog(x,er5,'-.+b')
hold on;
loglog(x,er6,'--+r')
hold on;
loglog(x,er7,'-+m')
hold on;
loglog(x,er8,'-+c')

% legend('bilinear, no IC renormalization','bilinear, with IC renormalization','bicubic, with IC renormalization','bicubic, no IC renormalization')

legend('no IC renormalization','modified m vector 1st term','modified m vector 2nd term','modified m vector 2nd term no numerator change', 'new m vector 2nd term, eps1')
xlabel('Subcell Grid Number')
ylabel('Absolute Error')