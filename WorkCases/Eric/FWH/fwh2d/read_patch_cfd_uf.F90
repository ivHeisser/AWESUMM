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

  ! Allocate storage for xy

  if(associated( xy )) deallocate( xy )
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

  close(80)

  err = 3

end subroutine read_patch_grid


! Data read from a file with r4 data when the code is compiled r8

subroutine read_patch( npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err, start
  real(4), allocatable, dimension(:,:,:) :: junk
  real(4) dtau
  integer i, n, ni, nn, var, m, nvars
  character(60) file_name, id

  ! Now open the file with the information about the flow variables

  write(id, '(I5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".q"

  open(UNIT=80, FILE = file_name, STATUS = 'OLD',form="UNFORMATTED")

  read(80) ni, nn, nvars, dtau

  if( ni .ne. npoints .or. nn .ne. ntimes ) then
     write(*,*) 'Error in q file for patch ', npatch, ni, npoints, &
          nn, nsamples
     stop
  end if

  ! Allocate the source terms
    
  if( nvars == 1 ) then
     solid_surface = .true.
     allocate( q(nsamples, npoints, 1) )
     allocate( junk(nsamples, npoints, 1) )
     read(80) junk
     q(:,:,1) = junk(:,:,1)
     deallocate(junk)
  else

     solid_surface = .false.

     if( nvars /= 4 ) then
        write(*,*) 'Fwh2d cannot handle ', nvars, ' variables as input '
        stop
     end if

     allocate( junk(nsamples, npoints, 4) )
     allocate( q(nsamples, npoints, 4) )
     read(80) junk
     q(:,:,:) = junk(:,:,:)
     deallocate(junk)
  end if

  close(80)

  err = 3

end subroutine read_patch
