subroutine read_patch_grid( npatch, err )
  use patches
  use mympi
  
  implicit none

  integer npatch, err
  integer idim, jdim, kdim

  character(60) file_name, id

  write(id, '(I5.5)') npatch
  id = adjustl(id)
  file_name = "fwh_" // id(1:len_trim(id)) // ".g"

  open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

  read(80,*) idim, jdim, kdim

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

  read(80,*) xyz

  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( npatch, ntimes, err )
  use read_patches
  use patches

  implicit none

  integer npatch, ntimes, err

  integer i, j, n, ni, nn
  FLOATS time, r, omega, wr, pressure
  CMPLX num, h0, h1, dg1, dg2, dg3, g
  character(60) file_name, id
  CMPLX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: amp = 1.d-1
  integer obs
  FLOATS, dimension(3) :: xyzs

  ! Flow through case using all vars

  solid_surface = .false.

  ! Allocate space

  if(allocated(q)) deallocate( q )
  allocate( q(nsamples, 5, imax, jmax) )

  ! Assign convenience pointers

  call assign_pointers( npatch )

  omega = TWO * TWO * PI / tmax

  do j = 1, jmax
     do i = 1, imax
        do n = 1, ntimes
           time = dble( n-1 ) * dt

           num = amp * exp(II * omega * time)
           call green( x(i,j), y(i,j), z(i,j), 0.d0, 0.d0, 0.d0, &
                omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
                ca, sa, cp, sp)

           ! green returns dg1 = dG/dxi   = -dG/dx
           !           and dg2 = dG/deta  = -dG/dy
           !           and dg3 = dG/dzeta = -dG/dz

           ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx 
           !              + V dphi/dy + W dphi/dz)
           ! Vel vector = grad(phi)

           q(n, 2, i, j) = real(- RHOo * num * (II * omega * g &
                - U1 * dg1 - U2 * dg2 - U3 * dg3))
           q(n, 1, i, j) = q(n, 2, i, j) + RHOo
           q(n, 2, i, j) = q(n, 2, i, j) + Po
           q(n, 3, i, j) = real( - num * dg1 ) + U1
           q(n, 4, i, j) = real( - num * dg2 ) + U2
           q(n, 5, i, j) = real( - num * dg3 ) + U3


           ! Add another source offset in y

!!$           num = 4.d0 * amp * exp(II * 0.125d0 * omega * time)
!!$           call green( x(i,j), y(i,j), z(i,j), 0.5d0, 0.d0, 1.d0, &
!!$                0.125d0*omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$                ca, sa, cp, sp)
!!$
!!$           q(n, 2, i, j) = q(n, 2, i, j) &
!!$                + real(- RHOo * num * (II * 0.125d0*omega * g &
!!$                - U1 * dg1 - U2 * dg2 - U3 * dg3))
!!$           q(n, 1, i, j) = q(n, 2, i, j) -Po + RHOo
!!$           q(n, 3, i, j) = q(n, 3, i, j) + real( - num * dg1 )
!!$           q(n, 4, i, j) = q(n, 4, i, j) + real( - num * dg2 )
!!$           q(n, 5, i, j) = q(n, 5, i, j) + real( - num * dg3 )


        end do
     end do
  end do

  err = 3

  current_q = current_q + 1

  if( npatch .eq. 1 ) then 

  ! Calculate the exact solution at the observer locations

  ! Read from the file observers3d.in
  ! format is the 
  ! LINE 1: number of observers
  ! LINE ?: x, y, z 
  open(UNIT=81, FILE = "observers3d.in", STATUS = 'UNKNOWN', form="FORMATTED")

  ! read the number of points

  read(81,*) obs

  do i = 1, obs

     read(81,*) xyzs

     write(id, '(I5)') i
     id = adjustl(id)
     file_name = "a_" // id(1:len_trim(id)) // ".dat"
       
     open(UNIT=88, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = 1, ntimes
        time = dble( n-1 ) * dt

        num = amp * exp(II * omega * time)
        call green( xyzs(1), xyzs(2), xyzs(3), 0.d0, 0.d0, 0.d0, &
             omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
             ca, sa, cp, sp)

        pressure = real(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2 - U3 * dg3))

        ! green returns dg1 = dG/dxi   = -dG/dx
        !           and dg2 = dG/deta  = -dG/dy
        !           and dg3 = dG/dzeta = -dG/dz

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx 
        !              + V dphi/dy + W dphi/dz)
        ! Vel vector = grad(phi)

        ! Add another source offset in y

!!$        num = 4.d0 * amp * exp(II * 0.125d0*omega * time)
!!$        call green( xyzs(1), xyzs(2), xyzs(3), 0.5d0, 0.d0, 1.d0, &
!!$             0.125d0*omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$             ca, sa, cp, sp)
!!$
!!$
!!$        pressure = pressure + real(- RHOo * num * (II * 0.125d0*omega * g &
!!$             - U1 * dg1 - U2 * dg2 - U3 * dg3))

        write(88,'(2(E20.12))') time, pressure

     end do

     close(88)

  end do

  close(81)

  end if

end subroutine read_patch
