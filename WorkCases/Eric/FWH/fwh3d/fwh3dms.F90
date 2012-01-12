! BECAUSE THE PROGRAM IS LICENSED FREE OF CHARGE, THERE IS NO WARRANTY
! FOR THE PROGRAM, TO THE EXTENT PERMITTED BY APPLICABLE LAW. EXCEPT
! WHEN OTHERWISE STATED IN WRITING THE COPYRIGHT HOLDERS AND/OR OTHER
! PARTIES PROVIDE THE PROGRAM "AS IS" WITHOUT WARRANTY OF ANY KIND,
! EITHER EXPRESSED OR IMPLIED, INCLUDING, BUT NOT LIMITED TO, THE
! IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
! PURPOSE. THE ENTIRE RISK AS TO THE QUALITY AND PERFORMANCE OF THE
! PROGRAM IS WITH YOU.  SHOULD THE PROGRAM PROVE DEFECTIVE, YOU ASSUME
! THE COST OF ALL NECESSARY SERVICING, REPAIR OR CORRECTION.
! 
! IN NO EVENT UNLESS REQUIRED BY APPLICABLE LAW OR AGREED TO IN
! WRITING WILL ANY COPYRIGHT HOLDER, OR ANY OTHER PARTY WHO MAY MODIFY
! AND/OR REDISTRIBUTE THE PROGRAM AS PERMITTED ABOVE, BE LIABLE TO YOU
! FOR DAMAGES, INCLUDING ANY GENERAL, SPECIAL, INCIDENTAL OR
! CONSEQUENTIAL DAMAGES ARISING OUT OF THE USE OR INABILITY TO USE THE
! PROGRAM (INCLUDING BUT NOT LIMITED TO LOSS OF DATA OR DATA BEING
! RENDERED INACCURATE OR LOSSES SUSTAINED BY YOU OR THIRD PARTIES OR A
! FAILURE OF THE PROGRAM TO OPERATE WITH ANY OTHER PROGRAMS), EVEN IF
! SUCH HOLDER OR OTHER PARTY HAS BEEN ADVISED OF THE POSSIBILITY OF SUCH
! DAMAGES.
! 
! THIS CODE IS EXPORT CONTROLLED. IT MAY NOT BE DISTRIBUTED UNDER ANY
! CIRCUMSTANCES. ONLY US CITIZENS WHO HAVE REQUESTED THIS CODE THROUGH
! PROPER CHANNELS AT NASA LaRC (Bob Grandle, r.e.grandle@larc.nasa.gov)
! ARE PERMITTED TO USE THIS CODE.
! 
! THIS CODE USES fftpack DEVELOPED BY THE NATIONAL CENTER FOR ATMOSPHERIC
! RESEARCH IN BOULDER, CO. ALL DISCLAIMERS ON THE USE OF THIS CODE ARE ALSO
! APPLICABLE TO USES OF THIS LIBRARY FOR OTHER PURPOSES.


! Master - slave mpi version of the FWH3D driver. This version should be
! used for heterogenous or non load balanced environments.

program fwh3d

  use patches
  use solver
  use read_patches
  use mympi

  implicit none

  logical mirrorx, mirrory, mirrorz
  logical done
  integer, dimension(:), allocatable :: patch_list 
  integer npatch, patch_end, patch_start

  ! Initialize mpi

  call get_id_info()

  ! 3D, frequency domain version of the FWH

  call read_input(mirrorx, mirrory, mirrorz)
  call init_patches()
  call init_solver()
  call init_read_patches(npatches)

  ! Sort the patches by size so that the biggest blocks are done first

  if( myid == MASTER ) then
     allocate( patch_list(npatches+num_tasks) )
     patch_list = 0
     call sort_patches(npatches, patch_list, npatches_used, usable_patches)
     write(12,*) patch_list
     close(12)
  end if

  ! Divide up the problem based on the number of patches for mpi.
  ! Use a master-slave paradigm. The master receives requests for data.
  ! The master replies with a patch number. It continues to pass out
  ! patch numbers until npatches+num_tasks-1 have been doled out. When 
  ! a task receives a patch number greater than npatches or less
  ! than 0, it stops asking for more data.

  if( myid == MASTER ) then
     npatch = 1

     do while( npatch < npatches + num_tasks )

!        write(*,*) 'END ', npatch, npatches + num_tasks, npatches, num_tasks

        call mpi_recv(task, 1, MPI_INTEGER, MPI_ANY_SOURCE, &
             10, MPI_COMM_WORLD, status, ierr)

        if( task < 0 .or. task > num_tasks - 1 ) then
           write(*,*) 'Bad task number ', task
           call mpi_abort(127, mpi_comm_world, ierr)
        end if

        call mpi_send(patch_list(npatch), 1, MPI_INTEGER, task, 20, &
             MPI_COMM_WORLD, ierr)

        write(*,*) 'NPATCH ', npatch, patch_list(npatch), ' ON ', task
        npatch = npatch + 1

     end do

     deallocate( patch_list )

  else

     done = .false.

     do while( .not. done )

        call mpi_send(myid, 1, MPI_INTEGER, MASTER, 10, &
             MPI_COMM_WORLD, ierr)
        call mpi_recv(npatch, 1, MPI_INTEGER, MASTER, &
             20, MPI_COMM_WORLD, status, ierr)
        
        if( npatch > 0 .and. npatch <= npatches ) then
        
           call get_sources( npatch )
           call process( npatch, .false., .false., .false. )
           if( mirrorx .or. mirrory .or. mirrorz ) then
              call process( npatch, mirrorx, mirrory, mirrorz )
           end if
        else
           done = .true.
        end if
     end do

  end if

  
  write(*,*) myid, ' Done processing data ', npatch
  call end_read_patches()
  call output( (patch_end - patch_start + 1) .ne. npatches )
  call cleanup_patches()
  call cleanup_solver()

  ! End mpi

  call mpi_finalize(ierr)

end program fwh3d


subroutine sort_patches(npatches, patch_list, npatches_used, usable_patches)
  use read_patches

  implicit none

  integer, dimension(npatches), INTENT(INOUT) :: patch_list
  integer npatches
  integer n, i, j, index
  integer, dimension(npatches) :: patch_pts
  integer npatches_used
  integer, dimension(npatches_used) :: usable_patches


  if( npatches_used == 0 ) then

     do n = 1, npatches
        patch_list(n) = n
        patch_pts(n) = idim(n) * jdim(n) * kdim(n)
     end do

  else

     do n = 1, npatches_used
        patch_list(n) = usable_patches(n)
        patch_pts(n) = idim(n) * jdim(n) * kdim(n)
     end do

     npatches = npatches_used
     
  end if

  ! Sort the list of the number of points in each patch

  do i = 1, npatches-1
     do j = i+1, npatches
        if( patch_pts(i) < patch_pts(j) ) then
           index          = patch_list(i)
           patch_list(i) = patch_list(j)
           patch_list(j) = index
           index          = patch_pts(i)
           patch_pts(i)   = patch_pts(j)
           patch_pts(j)   = index
        endif
     enddo
  enddo

end subroutine sort_patches

! This code was developed at NASA Langley Research Center by
! David P. Lockard 
! d.p.lockard@larc.nasa.gov
! (757) 864-6805
! NASA LaRC, MS 128
! Hampton, VA 23681
! 
! This code is distributed as is without any warranty. NASA LaRC assumes
! no responsibility for the accuracy of the results of this code.
!
! This code calculates the sound at various observers outside of a surface
! from the flow quantities on that surface. The equation is solved
! in dimensionless form using RHO, C, RHO C^2, L as the density, velocity, 
! pressure, length scales (Caps indicate ambient quantities). This is the
! frequency domain version of the code.
! 
! The dimensionless equation is
         
! H(f) rho' = - |  (F1(xi,eta,w) dG/dxi + F2 dG/deta + F3 dG/dzeta) dxi deta
!              f=0
!          
!             - | i w Q(xi,eta,w) G dxi deta
!
! and the quadrupole is neglected. F1, F2, F3, and Q have been implemented in 
! several ways depending on the type of input, but the default is
!
! F_i = (p delta_ij + rho( u_i - 2U_i)u_j + RHOo U_i U_j) df/dy_j
!
! Q = (rho u_i - RHOo U_i) df/dy_i
!
! where U_i is the mean velocity in the ith direction and u_i is the 
! perturbation velocity. G is the Green function. A general Green function
! is available that allows U1, U2, and U3 to be nonzero, but a faster version
! that requires U2=U3=0 is also available (green2.o).

! Two input files are required. 
! The format for observers3d.in is
! (number of observers)
! x,y,z,time1,time2
! where x,y,z is the location of the observer and is repeated for 
! each observer. time1 and time2 are not used in the frequency domain
! version of the code.
! obs3.c can be used to generate an observers3d.in file on a hemisphere of
! specified radius.
!
! fwh3d.in is the input deck

! EXAMPLE FWH3D Input file
!
!
! Patch Parameters
! npatches
! 3 
!
! Frequency (FFT) Parameters
! Domain,  Nsamples, Tmax, Min and Max Harmonics
! 0, 3072, 0.3162117, 1, 70 
!
! Time BLOCK Parameters
! NTblocks, Tmax_tot, Overlap, Window
! 1, 4.5, 0., 3
!
! Solver Parameters
! # of observers
! 360 
!
! Source Parameters
! Clockwise (-1->ccw, 0->use source, 1->cw, 3->read fwh.orient)
! 1
! X REPEATED FOR EACH PATCH
! 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
! Y REPEATED FOR EACH PATCH
! 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
!
! Mean Flow Parameters
! U, V, W
! 0.2, 0.0, 0.0
!
! Input Data Parameters
! Mirror X, Mirror Y, Mirror Z
! .false., .false., .false.
!
! Special Calculation Parameters
! Use surface list, Output source strengths
! .false., .false.  
!
! Debug Info
! Debug
! 0
!--------------------------------------------------------------------------
! For each patch (1 to npatches), the input files fwh3d_1.g and fwh3d_2.q
! are read in. These files can be in whatever format is desired as long as
! read_patch_???.F90 is modified appropriately. read_patch_mm.f90 calculates 
! the field from a monopole in flow. The grid files (fwh3d_?.g) are in ASCII
! and have the plot3d form
!-----------------------------
! (imax jmax kmax)
! x (for 1 to number of pts)
! y (for 1 to number of pts)
! z (for 1 to number of pts)
!-----------------------------
! The grid must really be a surface with one of imax, jmax, kmax = 1.
! The time-dependent data on the surface is generated internally, so no .q
! are required.
! 
! read_patch_cfd_uf.F90 reads .g and .q files in single precision, 
! unformatted FORTRAN. The form of fwh3d_?.g is the same as the ASCII version.
! The form of fwh3d_?.q is
! read() imax, jmax, kmax, nvars, (time steps)
! read q
! where q(number of time samples, nvars=number of vars, imax, jmax)
! and the variable is pressure for nvars=1. For nvars=5, var=1 is density, 
! var=2 is pressure, var=3 is u velocity, var=4 is v velocity, var=5 is
! w velocity and all quantities dimensionless. RHO_o for is the reference scale
! for density, RHO_o * C_o^2 for pressure (C_o is the speed of sound), and 
! C_o for the velocities.

! Domain = 0 means fwh3d_?.q is time domain data (The only one supported).
! Domain = 1 means fwh3d_?.q is frequency domain data 
! Nsamples is the number of time samples to read from fwh3d_1.q
!  The code will run much faster if nsamples can be factored into
!  combinations of 2, 3, 4, 5. Avoid large prime numbers!
! Tmax = (Nsamples+1) * dt where dt is the time spacing between samples
! Min and Max harmonics specify a range of mode numbers to calculate

! NTblocks should always be one - it is not used
! Tmax_tot, Overlap - NOT used
! Window = the windowing function.
!     0 -> Boxcar (use this for periodic data)
!     1 -> Hanning
!     2 -> Hamming
!     3 -> Hanning on the ends and boxcar (flat) in the middle

! # of observers = How many positions in the file observers3d.in to use

! Clockwise = specifies whether the input data (for ALL blocks) is
!  -1-> counterclockwise, 1-> clockwise, 0-> use the source positions on the 
!  next lines. The source positions specify a point that is within the surface.
!  BE CAREFUL with source positions, because they only work for simply 
!  connected regions. Clockwise=2 means use the sign of the source positions
!  on the next lines individually for each patch. Clockwise=3 means read
!  the file fwh.orient to determine the normals.
!  The format of fwh.orient is
!  npatches
!  (patch #) (type of surface in cfd grid) [repeated]
!  The type of surface grid is defined by either positive or
!  negative 1, 2, 3. The grid is assumed to be defined in a right
!  handed coordinate system for the normal calculation. If the
!  normal points in the correct direction, use a positive number.
!  If the normal is in the opposite direction, use a negative
!  number. The absolute value identifies whether the plane has i=constant (1)
!  j=constant (2) or k=constant (3).
!  When the data is coming from a structured CFD code using a right-handed
!  coordinate system, the normal will point in the positive i 
!  (or j or k) direction by default. Hence, at an i min boundary,
!  the entry in fwh.orient should be (1) to point out of the grid and 
!  (-1) to point into the grid. At an imax boundary (-1) points out of the
!  grid and (1) points into the grid. It is a good idea to set
!  debug to 1 and verify visually that the normals have been set correctly.
!
! X = x locations of the sources for each patch (only used if clockwise==0)
! Y = y locations of the sources for each patch (only used if clockwise==0)
! Z = z locations of the sources for each patch (only used if clockwise==0)

! U = velocity of the mean flow in the x direction
! V = velocity of the mean flow in the y direction
! W = velocity of the mean flow in the z direction
!
! Mirror x ... set to .true. will mirror the input data around the plane
!  x=0, y0, or z=0
!
! Use surface list set to .true. will read the ASCII text file fwh3d.list that
!  contains the patch numbers that should be included in the calculation. Each
!  patch number should be on a separate line.
!
! Output source strengths will dump out the FWH kernel function
! (abs value, re value, im value) as a function file for each patch
! along with the grid. The files are in plot3d format. This should only
! be used when calculating the solution for a single frequency. assemble.f90
! can be used to put the pieces together into a single file.
! 
! Debug of (0) turns off all debug output.
!  Debug of (1) will dump out extra information. The files n_#.g and n_#.f
!  contain information about the grid normals. The .g files are single grid
!  plot3d file in single precision unformatted FORTRAN. The .f files are
!  plot3d function files with the x, y, and z components of the normal and
!  the metrics (xi_x, xi_y, xi_z, eta_x, eta_y, eta_z) in the nine
!  variable locations.
!  Debug of (2) will dump out information about the source functions in
!  the time domain.
!  fort.# are ASCII files with the time vs fx, fy, fz, thickness, p, u, v, w
!  rho'. # is 201 + 200*(npatch-1)+i/10 for every 40th i and j = jmax/2.
!  Debug of (3) will dump out information about the source functions in
!  the frequency domain.
!  fort.# are ASCII files with (freq #) vs complex fx, fy, fz, thickness 
!  The code assemble.f90 can be used to assemble all of the normal grid 
!  and function files into single multigrid files.
!
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! The user is expected to write their own versions of the routines 
! read_patch_grid and read_patch. The code allows for an arbitrary number of 
! patches. read_patch_grid reads in the grid for each of the patches which are 
! typically named fwh3d_1.g, fwh3d_2.g ... read_patch reads in the time 
! histories of the flow variables from files typically named fwh3d_1.q...
! The file read_patch_cfd_uf.F90 uses the following file formats 
! (optional, but all of this data must somehow be read in) to read in data
! in unformatted FORTRAN.
!
! fwh3d_1.g => Single Precision, unformatted FORTRAN
!
!  read(80) imax, jmax, kmax    ! Read in the integer # of pts in this patch
!  read(80) (xyz(i,1),i=1,data % npoints) ! The x coordinates (real(4))
!  read(80) (xyz(i,2),i=1,data % npoints) ! The y coordinates (real(4))
!  read(80) (xyz(i,3),i=1,data % npoints) ! The z coordinates (real(4))
!  
! fwh3d_q.q => Single Precision, real(4)
!
!
!  read(80) imax, jmax, kmax, nvars, ntimes, ! 5 integers. 
!                      data%npoints = number of
!                      spatial points. ntimes = the number of time samples 
!                      (or frequencies) in the file. dtau = dimensionless 
!                      time step. The number of variables, either 1 or 5. 
!                      1 implies solid surface data.
!
!  read(80) data%q  ! where data%q has dimension (ntimes,nvars,imax,jmax)
!             1 or 5 is the number of variables in 3-D. The variables are
!             p or rho, p, u, v in that order. The velocities are in a frame
!             of reference moving with the source. Alternate choices are
!             already coded in patches.F90.
!

!============================================================================
! OUTPUT FILES
!
! t_?.dat
!   Time histories at each observer location. ? is the observer #. i.e. t_1.dat
!   corresponds to line 2 (the first observer) in observers3d.in. t_?.dat lists
!   the dimensionless time and perturbation pressure.
! 
! w_?.dat
!   Similar to t_?.dat except that this is frequency data. Output is easily
!   modified, but currently each line gives the dimensionless frequency,
!   the autospectra of the pressure, Gpp, and the phase.
!===========================================================================
