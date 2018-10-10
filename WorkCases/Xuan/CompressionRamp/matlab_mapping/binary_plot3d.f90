program main

      implicit none
       
      integer i
      integer j
      integer m
      integer n
      integer ni
      integer nj
      integer nblock
 
      real(8), allocatable :: x(:,:), y(:,:)

      open ( unit=7, form='formatted', file='xy_phys.dat', status='old' )
      open ( unit=8, form='unformatted', file='xy_phys_bi.xyz', status='unknown' )

      read(7,*) ni, nj
      allocate(x(ni,nj),y(ni,nj))
      read(7,*) (( x(i,j), i=1,ni), j=1,nj), (( y(i,j), i=1,ni), j=1,nj)

      write(8) ni, nj
      write(8) (( x(i,j), i=1,ni), j=1,nj), (( y(i,j), i=1,ni), j=1,nj)
end
