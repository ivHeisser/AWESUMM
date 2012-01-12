recursive subroutine read_patch_grid( npatch, err )
  use read_patches
  use patches
  use mympi
  
  implicit none

  integer npatch, err

  character*60 file_name, id

  if( solid_surface ) then
     write(*,*) 'Current patch reader incompatible is not for a solid surface '
     call mpi_abort(124, mpi_comm_world, ierr)
  end if

  if( npatch .ne. current_grid ) then
     call read_patch_grid( npatch-1, err )
  end if
  

  ! Allocate storage for xy and q

  if( kdim(npatch) .eq. 1 ) then
     imax = idim(npatch)
     jmax = jdim(npatch)
  else if( jdim(npatch) .eq. 1 ) then
     imax = idim(npatch)
     jmax = kdim(npatch)
  else if( idim(npatch) .eq. 1 ) then
     imax = jdim(npatch)
     jmax = kdim(npatch)
  else
     write(*,*) 'Patch ', npatch, ' is actually a volume'
     call mpi_abort(124, mpi_comm_world, ierr)
  end if

  if(allocated(xyz)) deallocate( xyz )
  allocate( xyz(imax, jmax, 3) )

  call assign_pointers( npatch )

  ! Read in the locations of the points

  read(80,*) xyz

  current_grid = current_grid + 1
  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( npatch, ntimes, err )
  use read_patches
  use patches
  use mympi

  implicit none

  integer npatch, ntimes, err

  integer i, j, n, ni, nn
  FLOATS time, r, omega, wr, dt, tstart, tstop
  COMPLEX num, h0, h1, dg1, dg2, dg3, g
  character*60 file_name, id
  COMPLEX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: amp = 1.d-1
  integer obs
  FLOATS, dimension(3) :: xyzs
  character*60 file_name, id
  FLOATS beta, ca, sa, cp, sp
  FLOATS UU1, UU2, UU3, pressure


  call assign_pointers( npatch )

  ! The Green function is set up for flow over a stationary source, but
  ! the FWH is expecting a moving source with stationary flow. Therefore,
  ! the sign of the velocities must be flipped.

  UU1 = - U1
  UU2 = - U2
  UU3 = - U3

  beta = sqrt(beta2)
  If( Mach > 0.d0 ) then
     sa = UU2 / Mach
     ca = sqrt(Mach*Mach - UU2*UU2) / Mach
     if( abs(ca) > 0.d0 ) then
        cp = UU1 / (Mach * ca)
        sp = UU3 / (Mach * ca)
     else
        cp = 1.d0
        sp = 0.d0
     end if
  else
     ca = 1.d0
     cp = 1.d0
     sa = 0.d0
     sp = 0.d0
  end if
  

  omega = nout * 2.d0 * PI / (16.d0 * 23.d0)
!  omega = 16.d0 * 2.d0 * PI / (tmax - tmin)
  omega = 4.d0 * PI / 11.5d0

  call assign_pointers( npatch )


  do j = 1, jmax
     do i = 1, imax
        do n = 1, ntimes
           time = tmin + dble( n-1 ) * dtau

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
                - UU1 * dg1 - UU2 * dg2 - UU3 * dg3))
           q(n, 1, i, j) = q(n, 2, i, j) + RHOo
           q(n, 2, i, j) = q(n, 2, i, j) + Po
           q(n, 3, i, j) = real( - num * dg1 )
           q(n, 4, i, j) = real( - num * dg2 )
           q(n, 5, i, j) = real( - num * dg3 )

!!$           if( i == 1 .and. j == 1 .and. npatch == 1 ) then
!!$              write(30,'(5(1x,E15.9))') time, q(n, 3, i, j), &
!!$                   q(n, 4, i, j), q(n, i, j, 5)
!!$           end if


           ! Add another source offset in y

!!$           call green( x(i,j), y(i,j), z(i,j), 0.5d0, 0.d0, 1.d0, &
!!$                omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$                ca, sa, cp, sp)
!!$
!!$           q(n, 2, i, j) = q(n, 2, i, j) &
!!$                + real(- RHOo * num * (II * omega * g &
!!$                - UU1 * dg1 - UU2 * dg2 - UU3 * dg3))
!!$           q(n, 1, i, j) = q(n, 2, i, j) -Po + RHOo
!!$           q(n, 3, i, j) = q(n, 3, i, j) + real( - num * dg1 )
!!$           q(n, 4, i, j) = q(n, 4, i, j) + real( - num * dg2 )
!!$           q(n, 5, i, j) = q(n, 5, i, j) + real( - num * dg3 )

        end do
     end do
  end do

  err = 3

  current_q = current_q + 1

  if( npatch .eq. 0 .and. myid == MASTER ) then 

  ! Calculate the exact solution at the observer locations

  ! Read from the file observers3d.in
  ! format is the 
  ! LINE 1: number of observers
  ! LINE ?: x, y, z, tstart, tstop
  open(UNIT=81, FILE = "observers3d.in", STATUS = 'UNKNOWN', form="FORMATTED")

  ! read the number of points

  read(81,*) obs

  do i = 1, obs

     read(81,*) xyzs, tstart, tstop

     dt = (tstop - tstart) / (nout - 1.d0)

     write(id, '(I5)') i
     id = adjustl(id)
     file_name = "a_" // id(1:len_trim(id)) // ".dat"
       
     open(UNIT=88, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = 1, nout
        time = tstart + dble( n-1 ) * dt

        num = amp * exp(II * omega * time)
        call green( xyzs(1), xyzs(2), xyzs(3), 0.d0, 0.d0, 0.d0, &
             omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
             ca, sa, cp, sp)

        pressure = real(- RHOo * num * (II * omega * g &
             - UU1 * dg1 - UU2 * dg2 - UU3 * dg3))

        ! green returns dg1 = dG/dxi   = -dG/dx
        !           and dg2 = dG/deta  = -dG/dy
        !           and dg3 = dG/dzeta = -dG/dz

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx 
        !              + V dphi/dy + W dphi/dz)
        ! Vel vector = grad(phi)


        ! Add another source offset in y

!!$        call green( xyzs(1), xyzs(2), xyzs(3), 0.5d0, 0.d0, 1.d0, &
!!$             omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
!!$             ca, sa, cp, sp)
!!$
!!$
!!$        pressure = pressure + real(- RHOo * num * (II * omega * g &
!!$             - UU1 * dg1 - UU2 * dg2 - UU3 * dg3))

        write(88,'(2(E20.12))') time, pressure

     end do

     close(88)

  end do

  close(81)

  end if

end subroutine read_patch
