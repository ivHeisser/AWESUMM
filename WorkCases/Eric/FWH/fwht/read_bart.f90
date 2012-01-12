subroutine read_patch_grid( data, npatch, err )

  use patches

  implicit none

  integer npatch, err, i
  real(4), allocatable, dimension(:,:) :: junk
  type (patch_type) data

  character*60 file_name, id
  
  write(id, '(I5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".g"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  ! read the number of points in the patch

  read(80) data % npoints

  write(*,*) 'Patch ', npatch, ' has ', data % npoints,' points'

  ! Allocate storage for xy and q

  allocate( data % xy(data % npoints, 2) )
  allocate( data % q(nsamples, data % npoints, 4) )

  ! Read in the locations of the points

  allocate( junk(data % npoints, 2) )

  read(80) (junk(i,1),i=1,data % npoints)
  read(80) (junk(i,2),i=1,data % npoints)

  do i = 1, data % npoints
     data % xy(i,1) = junk(i,1)
  end do

  do i = 1, data % npoints
     data % xy(i,2) = junk(i,2)
  end do

  deallocate( junk )

!!$  do err = 1, data % npoints
!!$     data % xy(err, 1) = data % xy(err, 1) - 0.4d0
!!$  end do

  close(80)

  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( data, npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err
  type (patch_type) data

  integer i, n, ni, nn
  FLOATS time, r, omega, wr, beta2, Mach
  COMPLEX num, h0, h1, dg1, dg2, g
  character*60 file_name, id
  COMPLEX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: amp = 1.d-4
  
  omega = 2.d0 * PI / 0.5d0
  omega = 2.d0 * PI / tmax


  call assign_pointers( npatch )

  ! Now open the file with the information about the flow variables

!!$  file_name = "fwh2d_" // id(1:len_trim(id)) // ".q"
!!$
!!$  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")
!!$     
!!$  read(80, *) ni, nn
!!$
!!$  if( ni .ne. data % nsamples .or. nn .ne. nsamples ) then
!!$     write(*,*) 'Error in q file for patch ', npatch, ni, data % npoints, &
!!$	  nn, nsamples
!!$  end if
!!$
!!$  read(80, *) q
!!$
!!$  close(80)


  Mach = sqrt(U1*U1 + U2*U2)
  beta2 = 1.d0 - Mach*Mach
  do i = 1, data % npoints
     do n = 1, ntimes
        time = dble( n-1 ) * dt

        num = amp * exp(II * omega * time)
        call green( x(i), y(i), 0.d0, 0.d0, omega, Mach, U1, U2, g, dg1, dg2)

        ! green returns dg1 = dG/dxi  = -dG/dx
        !           and dg2 = dG/deta = -dG/dy

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx+ V dphi/dy)

	data % q(n, i, 2) = real(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2))
	data % q(n, i, 1) = data % q(n, i, 2) + RHOo
	data % q(n, i, 2) = data % q(n, i, 2) + Po
	data % q(n, i, 3) = real( - num * dg1 )
	data % q(n, i, 4) = real( - num * dg2 )

     end do
  end do

  err = 3

end subroutine read_patch
