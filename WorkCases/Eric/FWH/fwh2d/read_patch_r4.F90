subroutine read_patch_grid( npatch, err )

  use patches

  implicit none

  integer npatch, err, i, ni, nj

  character(60) file_name, id
  
  write(file_name, '("fwh2d_",I5.5,".g")') npatch

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  ! read the number of points in the patch

  read(80) npoints

  write(*,*) 'Patch ', npatch, ' has ', npoints,' points'

  ! Allocate storage for xy

  if(associated( xy )) deallocate( xy )
  allocate( xy(npoints, 2) )

  ! Read in the locations of the points

  read(80) (xy(i,1), i=1,npoints), (xy(i,2), i=1,npoints)

  close(80)

  err = 3

end subroutine read_patch_grid


! Data read from a file

subroutine read_patch( npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err, start
  real(4) dtau
  real(4), allocatable, dimension(:,:,:) :: junk
  integer i, n, ni, nn, var, m, nvars, ns, np, nv
  character(60) file_name, id

  ! Now open the file with the information about the flow variables

  write(id, '(I5)') npatch
  id = adjustl(id)
  write(file_name, '("fwh_",I5.5,".q")') npatch
!  file_name = "fwh2d_" // id(1:len_trim(id)) // ".q"

  open(UNIT=80, FILE = file_name, STATUS = 'OLD',form="UNFORMATTED")

  read(80) ni, nvars, nn

  if( ni .ne. npoints .or. nn .ne. ntimes ) then
     write(*,*) 'Error in q file for patch ', npatch, ni, npoints, &
          nn, nsamples
     stop
  end if

  ! Allocate the source terms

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
     read(80) (((q(ns,np,nv), ns=1,nsamples), nv=1,4), np=1,npoints)

  end if

  close(80)

  do nv = 1, nvars
     do np = 1, npoints
        do ns = 1, nsamples

           if( isNaN( q(ns,np,nv) ) ) then
              write(*,*) 'NaN @ ', ns, np, nv

           end if
        end do
     end do
  end do


  err = 3

end subroutine read_patch
