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

! This is the driver for the 2d, frequency domain version of the code.

program fwh2d

  use patches
  use solver

  integer np
  
  ! 2D, frequency domain version of the FWH

  call read_input()
  call init_patches()
  call init_solver()

  do np = 1, npatches_used

     call get_sources(usable_patches(np))
     call process(usable_patches(np))

  end do

  call output()
  call cleanup_patches()
  call cleanup_solver()

end program fwh2d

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
! pressure, length scales (Caps indicate ambient quantities). 
! The dimensionless equation is
         
! H(f) rho' = - |  (F1(xi,eta,w) dG/dxi + F2(xi,eta,w) dG/deta) dxi deta
!              f=0
!          
!             - | i w Q(xi,eta,w) G dxi deta
!
! and the quadrupole is neglected. F1, F2, and Q have been implemented in 
! several ways depending on the type of input, but the default is
!
! F1 = (p delta_ij + rho( u_i - 2U_i)u_j + RHOo U_i U_j) df/dy_j
!
! Q = (rho u_i - RHOo U_i) df/dy_i
!
! where U_i is the mean velocity in the ith direction and u_i is the 
! perturbation velocity. G is the Green function. A general Green function
! is available that allows U1 and U2 to be nonzero, but a faster version
! that requires U2=0 is used by default.

! Two input files are required. 
! The format for observers.in is
! (number of observers)
! x,y
! where x,y is the location of the observer and is repeated for each observer.
! obs.c can be used to generate an observers.in file for a circle of
! specified radius.
!

! fwh2d.in is the input deck

! EXAMPLE FWH2D Input file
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
! 1, 4.5, 0., 1
!
! Solver Parameters
! # of observers
! 360 
!
! Source Parameters
! Clockwise (-1->ccw, 0->use source, 1->cw, 2->read file fwh2d.orient)
! 1
! X REPEATED FOR EACH PATCH
! 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
! Y REPEATED FOR EACH PATCH
! 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
!
! Mean Flow Parameters
! U, V
! 0.2, 0.0
!
! Debug Parameters
! Debug
! 0
!
! Special Calculation Parameters
! Use Patch List
! .true.
!
!
! For each patch (1 to npatches), the input files fwh2d_1.g and fwh2d_1.q
! are read in. These files can be in whatever format is desired as long as
! read_patch_???.F90 is modified appropriately. read_patch_mm.f90 calculates 
! the field from a monopole in flow. The grid files (fwh2d_?.g) are in ASCII
! and have the form
!-----------------------------
! (number of points)
! x (for 1 to number of pts)
! y (for 1 to number of pts)
!-----------------------------
! The time-dependent data on the surface is generated internally, so no .q
! are required.
! 
! read_patch_cfd_uf.F90 reads .g and .q files in the specified precision, 
! unformatted fortran. The form of fwh2d_?.g is the same as the ASCII version.
! The form of fwh2d_?.q is
! read() (number of points), (nvars), (number of time samples), (time step)
! read q
! where q(number of time samples, number of points, nvars=number of vars)
! and for nvars=1, the variable is pressure. For nvars = 4, var=1 is i
! density, var=2 is pressure, var=3 is u velocity, var=4 is
! v velocity and all quantities dimensionless. RHO_o for is the reference scale
! for density, RHO_o * C_o^2 for pressure (C_o is the speed of sound), and 
! C_o for the velocities. The velocities are in a frame of reference moving
! with the source (this can be changed in patches.F90).

! Domain = 0 means fwh2d_?.q is time domain data.
! Domain = 1 means fwh2d_?.q is frequency domain data.
! Nsamples is the number of time samples to use in fwh2d_1.q
! Tmax = (Nsamples+1) * dt where dt is the time spacing between samples
! Min and Max harmonics specify a range of mode numbers to calculate

! NTblocks should always be one - it is not used
! Tmax_tot, Overlap - NOT used
! Window = the windowing function.
!     0 -> Boxcar (use this for periodic data)
!     1 -> Hanning
!     2 -> Hamming
!     3 -> Hanning on the ends and boxcar (flat) in the middle

! # of observers = How many positions in the file observers.in to use
!  This number is also specified in observers.in. The smaller number will
!  be used.
!
! Clockwise = specifies whether the input data (for ALL blocks) is
!  -1-> counterclockwise, 1-> clockwise, 0-> use the source positions on the 
!  next lines. The source positions specify a point that is within the surface.
!  BE CAREFUL with source positions, because they only work for simply 
!  connected regions. 
!  Clockwise=2 means read
!  the file fwh2d.orient to determine the normals.
!  The format of fwh.orient is
!  npatches
!  (patch #) (type of surface in cfd grid) [repeated]
!  The type of surface grid is defined by either positive or
!  negative number. Only the sign matters. The grid is assumed to be 
!  defined in a right handed coordinate system for the normal
!  calculation. If the normal points in the correct direction, use a 
!  positive number. If the normal is in the opposite direction, use a 
!  negative number.
!
! X = x locations of the sources for each patch (only used if clockwise==0)
! Y = y locations of the sources for each patch (only used if clockwise==0)
!
! U = velocity of the mean flow in the x direction
! V = velocity of the mean flow in the y direction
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
!  
!  Use Patch list set to .true. will read the ASCII text file fwh3d.list that
!  contains the patch numbers that should be included in the calculation. Each
!  patch number should be on a separate line.
!
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! The user is expected to write their own versions of the routines 
! read_patch_grid and read_patch. The code allows for an arbitrary number of 
! patches. read_patch_grid reads in the grid for each of the patches that are 
! typically named fwh2d_1.g, fwh2d_2.g ... read_patch reads in the time 
! histories of the flow variables from files typically named fwh2d_1.q...
! The file read_patch_cfd_uf.F90 uses the following file formats 
! (optional, but all of this data must somehow be read in) to read in data
! in unformatted FORTRAN.
!
! fwh2d_1.g => Single Precision, ASCII
!
!  read(80) data % npoints       ! Read in the integer # of pts in this patch
!  read(80) (x(i),y(i)i=1,data % npoints) ! The x & y coordinates (real(4))
!  
! fwh2d_q.q => Single Precision, real(4)
!
!  read(80) data%npoints, nvars, ntimes, dtau ! 2 integers & a float. 
!                      data%npoints = number of
!                      spatial points. ntimes = the number of time samples 
!                      (or frequencies) in the file. dtau = dimensionless 
!                      time step. nvars is the number of variables, either 
!                      1 or 4. 1 implies solid surface data
!
!  read(80) data%q  ! where data%q has dimension (data%npoints, ntimes, nvars)
!             1 or 4 is the number of variables in 2-D. The variables are
!             p or rho, p, u, v in that order. The velocities are in a frame
!             of reference moving with the source. Alternate choices are
!             already coded in patches.F90.
!

!============================================================================
! OUTPUT FILES
!
! t_?.dat
!   Time histories at each observer location. ? is the observer #. i.e. t_1.dat
!   corresponds to line 2 (the first observer) in observers.in. t_?.dat lists
!   the dimensionless time and perturbation pressure.
! 
! w_?.dat
!   Similar to t_?.dat except that this is frequency data. Output is easily
!   modified, but currently each line gives the dimensionless frequency and
!   the autospectra of the pressure, Gpp
!=========================================================================
