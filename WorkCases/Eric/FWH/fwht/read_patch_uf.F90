subroutine read_patch_grid( npatch, err )
  use patches
  use mympi
  
  implicit none

  integer npatch, err
  integer idim, jdim, kdim

  character(80) file_name, id

  write(id, '(I5.5)') npatch
  id = adjustl(id)
  file_name = "fwh_" // id(1:len_trim(id)) // ".g"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  read(80) idim, jdim, kdim

  ! Allocate storage for xy

  if( kdim .eq. 1 ) then
     imax = idim
     jmax = jdim
  else if( jdim .eq. 1 ) then
     imax = idim
     jmax = kdim
  else if( idim .eq. 1 ) then
     imax = jdim
     jmax = kdim
  else
     write(*,*) 'Patch ', npatch, ' is actually a volume'
     call mpi_abort(124, mpi_comm_world, ierr)
  end if

  if(allocated(xyz)) deallocate( xyz )
  allocate( xyz(imax, jmax, 3) )

  call assign_pointers( npatch )

  ! Read in the locations of the points

  read(80) xyz

  close(80)

  ! Shift all z values down by 1.78229 so that the plate is at z=0

  xyz(:,:,3) = xyz(:,:,3) - 1.78229d0

  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( npatch, ntimes, err )
  use patches
  use mympi

  implicit none

  integer npatch, ntimes, err

  integer idim, jdim, kdim, n, nn, nvar
  character(80) file_name, id
  FLOATS UU1, UU2, UU3

  ! Allocate the q data and assign convenience pointers

  if(allocated(q)) deallocate( q )

  write(id, '(I5.5)') npatch
  id = adjustl(id)
  file_name = "fwh_" // id(1:len_trim(id)) // ".q"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  read(80) idim, jdim, kdim, nvar, nn

  if( nn .ne. nsamples .or. (nvar .ne. 1 .and. nvar .ne. 5) ) then
     write(*,*) 'Error in q file for patch ', npatch, nn, nsamples, nvar, &
          solid_surface
     call mpi_abort(127, mpi_comm_world, ierr)
  end if

  if( nvar .eq. 1 ) then
     solid_surface = .true.
     allocate( q(nsamples, 1, imax, jmax) )
  else
     solid_surface = .false.
     allocate( q(nsamples, 5, imax, jmax) )
  end if

  call assign_pointers( npatch )

  ! The data file only contains p for solid surface data
  ! but rho, p, u, v, w for penetrable surfaces

  read(80) q

  close(80)

  err = 3

end subroutine read_patch
