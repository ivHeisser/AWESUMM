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

  ! Allocate storage for xy

  if(associated( xy )) deallocate( xy )
  allocate( xy(npoints, 2) )

  call assign_pointers( npatch )

  ! Read in the locations of the points

  read(80,*) xy

  close(80)

  err = 3

end subroutine read_patch_grid


! Acoustic monopole in flow

subroutine read_patch( npatch, ntimes, err )

  use patches

  implicit none

  integer npatch, ntimes, err

  integer i, n, ni, nn
  FLOATS r, omega, wr, beta2, Mach
  CMPLX num, h0, h1, dg1, dg2, g
  character(60) file_name, id
  CMPLX, parameter :: II = (0.d0, 1.d0)
  FLOATS, parameter :: amp = 1.d-4
  
  omega = 2.d0 * PI / tmax

   ! Allocate the source terms
   
  solid_surface = .false.
  
  if( solid_surface ) then
     allocate( q(nsamples, npoints, 1) )
  else
     allocate( q(nsamples, npoints, 4) )
  end if
  
  call assign_pointers( npatch )


  Mach = sqrt(U1*U1 + U2*U2)
  beta2 = 1.d0 - Mach*Mach

  q = 0.d0

  ! Multiply by nsamples because the internal fft routines scales the data 
  ! by that number.

  ! Additionally, scale by 0.5d0 to get the same answer as from 
  ! read_patch_mm.F90 which inputs a REAL sequence. The FFT of the real 
  ! sequence gives half the amplitude in the + i k mode and the half the 
  ! complex conjugate for the imaginary mode.

  num = amp * nsamples * 0.5d0

  do i = 1, npoints
     n = 2
     
     call green( x(i), y(i), 0.d0, 0.d0, omega, Mach, U1, U2, g, dg1, dg2)

     ! green returns dg1 = dG/dxi  = -dG/dx
     !           and dg2 = dG/deta = -dG/dy

     ! p = - RHOo Do(phi)/Dt = -RHOo (dphi/dt + U dphi/dx+ V dphi/dy)

     q(n, i, 2) = real(- RHOo * num * (II * omega * g &
          - U1 * dg1 - U2 * dg2))
     q(n, i, 1) = q(n, i, 2)
     q(n, i, 2) = q(n, i, 2)
     q(n, i, 3) = real( - num * dg1 )
     q(n, i, 4) = real( - num * dg2 )

     n = 3

     q(n, i, 2) = aimag(- RHOo * num * (II * omega * g &
          - U1 * dg1 - U2 * dg2))
     q(n, i, 1) = q(n, i, 2)
     q(n, i, 2) = q(n, i, 2)
     q(n, i, 3) = aimag( - num * dg1 )
     q(n, i, 4) = aimag( - num * dg2 )

  end do

  err = 3

end subroutine read_patch
