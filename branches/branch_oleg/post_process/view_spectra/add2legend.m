function   add2legend(str)

%first get current legend strings
a =get(legend,'UserData' );

if( isempty(a))  
    legend( str);
else
    legend( strvcat( char(a.lstrings),str));
end