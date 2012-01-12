program gridit

  integer i, j, k
  integer imax, jmax, kmax
  real(8) dx, dy, dz
  real(8) corners(3,4)
  real(8), dimension(:,:,:,:), allocatable :: xyz


  write(*,*) 'Enter the coordinates of the max min of x '

  read(*,*) xmin, xmax

  write(*,*) 'Enter the coordinates of the max min of y '

  read(*,*) ymin, ymax

  write(*,*) 'Enter the coordinates of the max min of z '

  read(*,*) zmin, zmax

  write(*,*) 'Enter the number of points in the i, j, k directions '
  read(*,*) imax, jmax, kmax


  dx = (xmax - xmin) / dble(imax - 1)
  dy = (ymax - ymin) / dble(jmax - 1)
  dz = (zmax - zmin) / dble(kmax - 1)

  ! Write the header of the plot3d multigrid file

  open(unit=10, file='fwh3d.g', form='formatted', status='unknown')

  write(10,*) 2
  write(10,*) imax, jmax, 1, imax, jmax, 1


  ! Now do the kmin and kmax surfaces

  allocate( xyz(imax, jmax, 1, 3) )

  k = 1
  do j = 1, jmax
     do i = 1, imax

        xyz(i,j,k,1) = xmin + (i-1) * dx
        xyz(i,j,k,2) = ymin + (j-1) * dy
        xyz(i,j,k,3) = zmin

     end do
  end do

  write(10,*) xyz

  xyz(:,:,:,3) = zmax
  write(10,*) xyz


  deallocate( xyz )


  close(10)


end program gridit
