subroutine read_patch_grid( npatch, err )
  use patches
  use mympi
  
  implicit none

  integer npatch, err, j

  character(60) file_name, id

  write(id, '(I5.5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".g"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  read(80) imax

  ! Allocate storage for xy

  jmax = 3

  if(allocated(xyz)) deallocate( xyz )
  allocate( xyz(imax, jmax, 3) )

  call assign_pointers( npatch )

  ! Read in the locations of the points

  read(80) xyz(:,1,1:2)

  close(80)

  ! Copy over the plane of xy data
  ! Make the grid go from -0.5 to 0.5 in z

  xyz(:,1,3) = -0.5d0

  do j = 2, jmax
     xyz(:,j,1:2) = xyz(:,1,1:2)
     xyz(:,j,3) = -0.5d0 + 1.d0 * dble(j-1) / dble(jmax-1)
  end do

  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( npatch, ntimes, err )
  use patches
  use mympi

  implicit none

  integer npatch, ntimes, err, j

  integer idim, n, nn, nvar
  character(60) file_name, id
  FLOATS UU1, UU2, UU3

  write(id, '(I5.5)') npatch
  id = adjustl(id)
  file_name = "fwh_" // id(1:len_trim(id)) // ".q"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  read(80) idim, nvar, nn

  if( nn .ne. nsamples .or. idim .ne. imax ) then 
     write(*,*) 'Error in q file for patch ', npatch, nn, nsamples, nvar, &
          idim, imax

     call mpi_abort(127, mpi_comm_world, ierr)
  end if

  ! Allocate space

  if(allocated(q)) deallocate( q )
  allocate( q(nsamples, 5, imax, jmax) )

  ! Assign convenience pointers

  call assign_pointers( npatch )

  ! The data file only contains p for solid surface data
  ! but rho, p, u, v, w for penetrable surfaces

  if( nvar == 1 ) then

     read(80) q(:,1,:,1)
     solid_surface = .true.

  else

     read(80) q(:,1:4,:,1)
     q(:,5,:,:) = 0.d0
     solid_surface = .false.

  end if

  close(80)

  do j = 2, jmax
     q(:,:,:,j) = q(:,:,:,1)
  end do

  err = 3

end subroutine read_patch
