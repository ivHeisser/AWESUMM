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
  write(10,*) imax, 1, kmax, imax, 1, kmax




  ! Now do the jmin, jmax surfaces

  allocate( xyz(imax, 1, kmax, 3) )

  j = 1
  do k = 1, kmax
     do i = 1, imax

        xyz(i,j,k,1) = xmin + (i-1) * dx
        xyz(i,j,k,3) = zmin + (k-1) * dz
!        xyz(i,j,k,2) = ymin - &
!             abs(ymin)*(i-1)*(imax-i)*(k-1)*(kmax-k)*16.d0/(imax**2*jmax**2)
        xyz(i,j,k,2) = ymin - 0.5d0 * sqrt(xmin**2-xyz(i,j,k,1)**2) &
             - 0.5d0 * sqrt(zmin**2-xyz(i,j,k,3)**2)
             
        
     end do
  end do

  write(10,*) xyz

  xyz(:,:,:,2) = ymax
  write(10,*) xyz


  deallocate( xyz )



  close(10)


end program gridit
