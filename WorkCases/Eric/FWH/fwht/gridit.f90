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

  write(10,*) 6
  write(10,*) 1, jmax, kmax, 1, jmax, kmax, &
       imax, 1, kmax, imax, 1, kmax, &
       imax, jmax, 1, imax, jmax, 1


  ! First do the imin, imax surfaces


  allocate( xyz(1, jmax, kmax, 3) )

  i = 1
  do k = 1, kmax
     do j = 1, jmax

        xyz(i,j,k,1) = xmin
        xyz(i,j,k,2) = ymin + (j-1) * dy
        xyz(i,j,k,3) = zmin + (k-1) * dz

     end do
  end do

  write(10,*) xyz

  xyz(:,:,:,1) = xmax

  write(10,*) xyz


  ! Now do the jmin, jmax surfaces

  deallocate( xyz )

  allocate( xyz(imax, 1, kmax, 3) )

  j = 1
  do k = 1, kmax
     do i = 1, imax

        xyz(i,j,k,1) = xmin + (i-1) * dx
        xyz(i,j,k,2) = ymin
        xyz(i,j,k,3) = zmin + (k-1) * dz
        
     end do
  end do

  write(10,*) xyz

  xyz(:,:,:,2) = ymax
  write(10,*) xyz


  ! Now do the kmin and kmax surfaces

  deallocate( xyz )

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


  close(10)


end program gridit
