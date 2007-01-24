function output = plotExact(testcase, t, n)
% testcase is which test case solution to plot
% t is what output time to plot
% n is the number of grid points used in the solution

if (t == 0) 
    t=.00001;
end
if ( testcase == 4) 
    xmin=-1;
    xmax=1;
    dx=(xmax-xmin)/n;
    x=xmin:dx:xmax;
    xL=-1/3;
    xR=1/3;
    for i=1:length(x)
        if ( x(i) >= xL & x(i) < xL+t ) 
            y(i) = (x(i)-xL)/t;
        elseif ( x(i) >= xL+t & x(i) < xR+t/2 ) 
            y(i) = 1;
        else
            y(i) = 0;
        end
    end

    hold on
    plot(x,y,'-b')
    hold off
    shg
    
    
end
   