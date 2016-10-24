  PROGRAM main
  implicit none
  real (8), dimension(2000) :: x, y
  integer :: i, n, io, j
  real (8) :: r, h
  
  n=541
  h=28.0
  open(unit=1, file='bnd_coords', status='old')

  do i = 1,n
    read(1,*) x(i), y(i)
  enddo

  read(1,*)

  j=0
  do i = 1,n+1
    read(1,*,iostat=io) x(2*n-i+1), y(2*n-i+1)
    if(io == 0) then
      j = j+1
    else
      print *, 'error occurs when reading'
    endif
  enddo
  print *, j

  open(unit=2, file='bnd_coords.dat', status='unknown')

  do i = 1,n
    write(2,'(2(E14.7))') x(i)/h, y(i)/h
  enddo

  r = (n-1)*0.1
  i = 0
  do while ( r .le. 9.0*h - (n-1)*0.1 )
    r = r + 0.1
    write(2,'(2(E14.7))') r/h, 0.0
  end do

  do i = 2,n
    write(2,'(2(E14.7))') x(n+i)/h, y(n+i)/h
  enddo

  END 
