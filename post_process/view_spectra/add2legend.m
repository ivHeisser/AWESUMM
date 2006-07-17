function   add2legend(str)
%
% presentation_type
% 0 screen large plots and text, small legend text to see lots of info
% 1 all large text for overheads
global presentation_type


%first get current legend strings
a =get(legend,'UserData' );

if( isempty(a))  
    legend( str);
else
    legend( strvcat( char(a.lstrings),str));
end

if( presentation_type == 0 )
  set(a,'FontSize',10)
elseif ( presentation_type == 1 )
  set(a,'FontSize',24)
end

