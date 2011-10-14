for i = 0:15
	subplot(2, 1, 1)
	showme3D('det2D_E0725_B025_j7.', 'Density', i, 'solution')
	pause(.01)
end