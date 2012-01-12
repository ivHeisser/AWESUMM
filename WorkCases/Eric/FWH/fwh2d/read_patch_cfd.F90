subroutine read_patch_grid( npatch, err )

  use patches

  implicit none

  integer npatch, err, i
  real(4), allocatable, dimension(:,:) :: junk

  character(60) file_name, id
  
  write(id, '(I5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".g"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  ! read the number of points in the patch

  read(80) npoints

  write(*,*) 'Patch ', npatch, ' has ', npoints,' points'

  ! Allocate storage for xy and q

  allocate( xy(npoints, 2) )

  ! Read in the locations of the points

  allocate( junk(npoints, 2) )

  read(80) (junk(i,1),i=1,npoints)
  read(80) (junk(i,2),i=1,npoints)

  do i = 1, npoints
     xy(i,1) = junk(i,1)
  end do

  do i = 1, npoints
     xy(i,2) = junk(i,2)
  end do

  deallocate( junk )

!!$  do err = 1, npoints
!!$     xy(err, 1) = xy(err, 1) - 0.4d0
!!$  end do

  close(80)

  err = 3

end subroutine read_patch_grid


! Data read from a file

subroutine read_patch( npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err, start
  real(4) junk, dtau
  integer i, n, ni, nn, var, m
  character(60) file_name, id
  
  call assign_pointers( npatch )

  ! Now open the file with the information about the flow variables

  write(id, '(I5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".q"

  open(UNIT=80, FILE = file_name, STATUS = 'OLD', &
       access="DIRECT",form="UNFORMATTED",recl=4)

  read(80, rec=1) ni
  read(80, rec=2) nn
  read(80, rec=3) dtau

  if( ni .ne. npoints .or. nn < ntimes) then
     write(*,*) 'Error in q file for patch ', npatch, ni, npoints, &
          nn, nsamples
     stop
  end if

  
  if( solid_surface ) then
     nvars = 1
     allocate( q(nsamples, npoints, 1) )
  else
     nvars = 4
     allocate( q(nsamples, npoints, 4) )
  end if

  ! Read in rho, p, u, v
  do var = 1, nvars
     start = 3 + (var - 1) * npoints * nn
     do i = 1, npoints
        do n = 1, ntimes
           
           read(80, rec=start+n+nn*(i-1)) junk
           q(n, i, var) = junk
        end do
     end do
  end do


  close(80)



  err = 3

end subroutine read_patch
