subroutine read_patch_grid( npatch, err )

  use patches

  implicit none

  integer npatch, err

  character(60) file_name, id
  
  write(id, '(I5)') npatch
  id = adjustl(id)
  file_name = "fwh2d_" // id(1:len_trim(id)) // ".g"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

  ! read the number of points in the patch

  read(80,*) npoints

  ! Allocate storage for xy and q

  if(associated( xy )) deallocate( xy )
  allocate( xy(npoints, 2) )

  call assign_pointers( npatch )

  ! Read in the locations of the points

  read(80,*) xy

!!$  do err = 1, npoints
!!$     xy(err, 1) = xy(err, 1) - 0.4d0
!!$  end do

  close(80)

  write(*,*) 'Reading grid for patch ', npatch

  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err

  integer i, n, ni, nn
  FLOATS time, r, omega, wr, beta2, Mach
  CMPLX num, h0, h1, dg1, dg2, g
  character(60) file_name, id
  CMPLX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: amp = 1.d-2
  FLOATS pressure
  integer obs
  FLOATS, dimension(2) :: xys
  
  write(*,*) 'Reading q for patch ', npatch

  ! Allocate the source terms
   
  solid_surface = .false.
 
  if( solid_surface ) then
     allocate( q(nsamples, npoints, 1) )
  else
     allocate( q(nsamples, npoints, 4) )
  end if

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
!!$  if( ni .ne. nsamples .or. nn .ne. nsamples ) then
!!$     write(*,*) 'Error in q file for patch ', npatch, ni, npoints, &
!!$	  nn, nsamples
!!$  end if
!!$
!!$  read(80, *) q
!!$
!!$  close(80)


  Mach = sqrt(U1*U1 + U2*U2)
  beta2 = 1.d0 - Mach*Mach
  do i = 1, npoints
     do n = 1, ntimes
        time = dble( n-1 ) * dt

        num = amp * exp(II * omega * time)
        call green( x(i), y(i), 0.d0, 0.d0, omega, Mach, U1, U2, g, dg1, dg2)

        ! green returns dg1 = dG/dxi  = -dG/dx
        !           and dg2 = dG/deta = -dG/dy

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx+ V dphi/dy)

        q(n, i, 2) = real(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2))
        q(n, i, 1) = q(n, i, 2) + RHOo
        q(n, i, 2) = q(n, i, 2) + Po
        q(n, i, 3) = real( - num * dg1 ) + U1
        q(n, i, 4) = real( - num * dg2 ) + U2

     end do
  end do

  err = 3

  if( npatch .ne. 1 ) return

  ! Calculate the exact solution at the observer locations

  ! Read from the file observers.in
  ! format is the 
  ! LINE 1: number of observers
  ! LINE ?: x, y, z 
  open(UNIT=81, FILE = "observers.in", STATUS = 'UNKNOWN', form="FORMATTED")

  ! read the number of points

  read(81,*) obs

  do i = 1, obs

     read(81,*) xys

     write(id, '(I5)') i
     id = adjustl(id)
     file_name = "a_" // id(1:len_trim(id)) // ".dat"
       
     open(UNIT=88, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = 1, ntimes
        time = dble( n-1 ) * dt

        num = amp * exp(II * omega * time)
        call green( xys(1), xys(2), 0.d0, 0.d0, omega, Mach, &
             U1, U2, g, dg1, dg2)

        ! green returns dg1 = dG/dxi  = -dG/dx
        !           and dg2 = dG/deta = -dG/dy

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx+ V dphi/dy)

        pressure = real(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2))

        write(88,'(2(E20.12))') time, pressure

     end do

     close(88)

  end do

  close(81)


end subroutine read_patch
