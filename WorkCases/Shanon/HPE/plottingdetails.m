function plottingdetails(vec_for_axis, vec_for_clim, title_name, grid)
hold on


  title(title_name, 'fontsize', 25)
  xlabel('x', 'FontSize', 25)
  ylabel('z, depth', 'FontSize', 25)
  if grid==0
  colorbar('fontsize', 15, 'location','southoutside')
  set(gca, 'CLim', vec_for_clim)
  end
  
  axis equal
  axis(vec_for_axis)

 % [0, 1, -1.2, 0]
  set(gca,  'FontSize',20) 



end