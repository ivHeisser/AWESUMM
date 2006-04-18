%
% This routine is used to add markers to a plot but
% to make sure they are evenly spaced out.
function plot_add_sparse_marker(x,y,marker,spacing)
global lw
%keyboard
lastx = x(1);
plot(x(1),y(1),marker,'MarkerSize',8,'LineWidth',lw);
for i = 2:length(x)
  %i
  %x(i) - lastx
  %spacing
  %keyboard
  if( x(i) - lastx > spacing ) 
    plot(x(i),y(i),marker,'MarkerSize',8,'LineWidth',lw);
    lastx = x(i);
  end

end
