recursive subroutine read_patch_grid( npatch, err )
  use read_patches
  use patches
  use mympi
  
  implicit none

  integer npatch, err

  character(60) file_name, id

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

  implicit none

  integer npatch, ntimes, err

  integer i, j, n, ni, nn
  FLOATS time, r, omega, wr
  CMPLX num, h0, h1, dg1, dg2, dg3, g
  character(60) file_name, id
  CMPLX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: amp = 1.d-4
  integer obs
  FLOATS, dimension(3) :: xyzs
  character*60 file_name, id

  ! Flow through case using all vars

  solid_surface = .false.

  ! Allocate space

  if(allocated(q)) deallocate( q )
  allocate( q(nsamples, 5, imax, jmax) )

  ! Allocate the q data and assign convenience pointers

  call assign_pointers( npatch )

  ! set the frequency

  omega = 2.d0 * PI / tmax

  ! Zero out everything

  q = 0.d0

  num = amp * nsamples * 0.5d0 ! FFT normalization and the amplitude

  do j = 1, jmax
     do i = 1, imax
        n = 2

        call green( x(i,j), y(i,j), z(i,j), 0.d0, 0.d0, 0.d0, &
             omega, Mach, g, dg1, dg2, dg3, beta, beta2, &
             ca, sa, cp, sp)

        ! green returns dg1 = dG/dxi   = -dG/dx
        !           and dg2 = dG/deta  = -dG/dy
        !           and dg3 = dG/dzeta = -dG/dz

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx 
        !              + V dphi/dy + W dphi/dz)
        ! rho = p
        ! Vel vector = grad(phi)

        q(n, 2, i, j) = real(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2 - U3 * dg3))
        q(n, 1, i, j) = q(n, 2, i, j)
        q(n, 3, i, j) = real( - num * dg1 )
        q(n, 4, i, j) = real( - num * dg2 )
        q(n, 5, i, j) = real( - num * dg3 )

        n = 3

        q(n, 2, i, j) = aimag(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2 - U3 * dg3))
        q(n, 1, i, j) = q(n, 2, i, j)
        q(n, 3, i, j) = aimag( - num * dg1 )
        q(n, 4, i, j) = aimag( - num * dg2 )
        q(n, 5, i, j) = aimag( - num * dg3 )

     end do
  end do

  err = 3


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

        ! green returns dg1 = dG/dxi   = -dG/dx
        !           and dg2 = dG/deta  = -dG/dy
        !           and dg3 = dG/dzeta = -dG/dz

        ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx 
        !              + V dphi/dy + W dphi/dz)
        ! Vel vector = grad(phi)

        write(88,'(2(E20.12))') time, real(- RHOo * num * (II * omega * g &
             - U1 * dg1 - U2 * dg2 - U3 * dg3))

     end do

     close(88)

  end do

  close(81)

  end if

end subroutine read_patch
