subroutine read_patch_grid( npatch, err )

  use patches

  implicit none

  integer npatch, err, i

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

  read(80) (xy(i,1),i=1,npoints)
  read(80) (xy(i,2),i=1,npoints)

  close(80)

  err = 3

end subroutine read_patch_grid


! Data read from a file with precision that matches the way the code
! was compiled.

subroutine read_patch( npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err, start
  FLOATS dtau
  integer i, n, ni, nn, var, m, nvars
  character(60) file_name, id

  ! Now open the file with the information about the flow variables

  write(id, '(I5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".q"

  open(UNIT=80, FILE = file_name, STATUS = 'OLD',form="UNFORMATTED")

  read(80) ni, nvars, nn, dtau

  if( ni .ne. npoints .or. nn .ne. ntimes ) then
     write(*,*) 'Error in q file for patch ', npatch, ni, npoints, &
          nn, nsamples
     stop
  end if

  ! Allocate the q terms and read
    
  if( nvars == 1 ) then
     solid_surface = .true.
     allocate( q(nsamples, npoints, 1) )
     read(80) q
  else
     solid_surface = .false.

     if( nvars /= 4 ) then
        write(*,*) 'Fwh2d cannot handle ', nvars, ' variables as input '
        stop
     end if

     allocate( q(nsamples, npoints, 4) )
     read(80) q
  end if

  close(80)

  err = 3

end subroutine read_patch
