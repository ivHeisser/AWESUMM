subroutine read_input(mirrorx, mirrory, mirrorz)

  use patches
  use solver
  use mympi

  implicit none

  logical mirrorx, mirrory, mirrorz
  integer unit, i, ngmax, ng
  logical isthere
  character(80) :: title
  integer, dimension(15) :: int_array
  FLOATS, dimension(13) :: floats_array

  solid_surface = .false.

  if( myid == MASTER ) then
     unit = 6

     inquire(FILE = 'fwh3d.in', EXIST = isthere)
     if (isthere) then
        open(UNIT=77, FILE='fwh3d.in', FORM='FORMATTED', STATUS='OLD')
     else
        write(*,*) 'Program failed -- Input file fwh3d.in does not exist '
        stop
     endif


     read(77,'(a80)') title
     write(unit, *) title
     read(77,*)
     read(77,*)
     read(77,*) 
     read(77,*) 

     !
     !-------------------Patch-------------------------------------------------
     !

     write(unit,*) 'Patch Parameters'
     write(unit,*) 'Number of patches'
     read(77,*) npatches
     write(unit,*) Npatches

     read(77,*)
     read(77,*) 
     read(77,*) 

     !
     !-------------------FFT-------------------------------------------------
     !

     write(unit,*) 'Frequency (FFT) Parameters'
     write(unit,*) 'Domain,  Nsamples, Tmax, Min and Max Harmonics'
     read(77,*) domain, nsamples, tmax, freq_min, freq_max

     ! The number of frequencies * 2

     nmodes = nsamples - (1-mod(nsamples,2))

     ! adjust the input freqs to what is used internally because the complex
     ! numbers are stored as pairs in real arrays

     freq_min = max(2, freq_min*2)
     freq_max = min(nmodes, freq_max*2)

     write(unit,*) domain, nsamples, tmax, freq_min/2, freq_max/2

     read(77,*)
     read(77,*) 
     read(77,*) 

     !
     !-------------------BLOCK-------------------------------------------------
     !

     write(unit,*) 'Time BLOCK Parameters'
     write(unit,*) 'NTblocks, Tmax_tot, Overlap, Window'
     read(77,*) ntblocks, tmax_tot, overlap, window

     if( ntblocks <= 1 ) then
        tmax_tot = tmax
        ntblocks = 1
        overlap = 0.d0
     else if( tmax_tot / tmax < ntblocks ) then
        ntblocks = (tmax_tot-tmax) / ((1.d0 - overlap) * tmax) + 1
        write(unit,*) 'Adjusting ntblocks '
     end if

     write(unit,*) ntblocks, tmax_tot, overlap, window

     read(77,*)
     read(77,*) 
     read(77,*) 

     !
     !-------------------Solver-------------------------------------------------
     !
     write(unit,*) 'Solver Parameters'
     write(unit,*) '# of observers'
     read(77,*) nobservers
     write(unit,*) nobservers

     read(77,*)
     read(77,*) 
     read(77,*) 

     !
     !-------------------Source-------------------------------------------------
     !

     allocate(xsource (npatches) )
     allocate(ysource (npatches) )
     allocate(zsource (npatches) )

     write(unit,*) 'Source Parameters'
     write(unit,*) 'Clockwise(-1->ccw,0->use source,1->cw, 3->read fwh.orient)'
     read(77,*) clockwise
     write(unit,*) clockwise
     read(77,*) 
     write(unit,*) 'X REPEATED FOR EACH PATCH'


     if( clockwise == 3 ) then

        ! read from fwh.orient into xsource and then use the sign of xsource
        ! The format of fwh.orient is
        ! npatches
        ! (patch #) (type of surface in cfd grid) [repeated]
        ! The type of surface grid is defined by either positive or
        ! negative 1, 2, 3. The grid is assumed to be defined in a right
        ! handed coordinate system for the normal calculation. If the
        ! normal points in the correct direction, use a positive number.
        ! If the normal is in the opposite direction, use a negative
        ! number. The value identifies whether the plane has i=constant (1)
        ! j=constant (2) or k=constant (3).
        !  When the data is coming from a structured CFD code using a 
        ! right-handed coordinate system, the normal will point in the 
        ! positive i (or j or k) direction by default. Hence, at an 
        ! i min boundary, the entry in fwh.orient should be (1) to point 
        ! out of the grid and (-1) to point into the grid. At an imax 
        ! boundary (-1) points out of the grid and (1) points into the grid. 
        ! It is a good idea to set  debug to 1 and verify visually 
        ! that the normals have been set correctly.

        ! skip the sections that read in the xsource ...

        ysource = 0.d0
        zsource = 0.d0

        read(77,*)
        read(77,*)
        read(77,*)
        read(77,*)
        read(77,*)

        ! Get the information from the file

        inquire(FILE = 'fwh.orient', EXIST = isthere)
        if (isthere) then
           open(UNIT=88, FILE='fwh.orient', FORM='FORMATTED', STATUS='OLD')
        else
           write(*,*) 'Program failed - Input file fwh.orient does not exist '
           call mpi_abort(112, mpi_comm_world, ierr)
        endif

        read(88,*) ngmax

        if( ngmax < npatches ) then
           write(*,*) 'Not enough patches in fwh.orient '
           call mpi_abort(113, mpi_comm_world, ierr)
        end if

        do i = 1, npatches
           read(88,*) ng, xsource(i)

           ! The behavior in the j (2) direction is flipped because we use
           ! i,j internally for i,k which is not a cyclic permutation

           if( abs(xsource(i)) == 2 ) then
              xsource(i) = - xsource(i)
           end if
        end do

        close(88)

        clockwise = 2

     else if( clockwise == 0 ) then

        read(77,*) (xsource(i), i = 1, npatches)
        write(unit,*) (xsource(i), i = 1, npatches)

        read(77,*)
        write(unit,*) 'Y REPEATED FOR EACH PATCH'
        read(77,*) (ysource(i), i = 1, npatches)
        write(unit,*) (ysource(i), i = 1, npatches)

        read(77,*)
        write(unit,*) 'Z REPEATED FOR EACH PATCH'
        read(77,*) (zsource(i), i = 1, npatches)
        write(unit,*) (zsource(i), i = 1, npatches)

        else

        ysource = 0.d0
        zsource = 0.d0

        read(77,*)
        read(77,*)
        read(77,*)
        read(77,*)
        read(77,*)

     end if


     read(77,*)
     read(77,*) 
     read(77,*) 

     !
     !-------------------Mean Flow--------------------------------------------
     !
     write(unit,*) 'Mean Flow Parameters (Opposite sign of surface velocities)'
     write(unit,*) 'U, V, W'
     read(77,*) U1, U2, U3
     write(unit,*) U1, U2, U3

     ! Calculate some flow parameters based on the flow field

     Mach = sqrt(U1*U1 + U2*U2 + U3*U3)
     beta2 = 1.d0 - Mach*Mach
     beta = sqrt(beta2)

     If( Mach > 0.d0 ) then
        sa = U2 / Mach
        ca = sqrt(Mach*Mach - U2*U2) / Mach
        if( abs(ca) > 0.d0 ) then
           cp = U1 / (Mach * ca)
           sp = U3 / (Mach * ca)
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


     write(unit,*) 'Mean Flow Parameters'
     write(unit,*) 'Mach, beta, beta2'
     write(unit,*) Mach, beta, beta2
     write(unit,*) 'cos(alpha), sin(alpha), cos(phi), sin(phi)'
     write(unit,*) ca, sa, cp, sp


     read(77,*)
     read(77,*)
     read(77,*)

     !
     !-------------------Input Data--------------------------------------
     !

     write(unit,*) 'Input Data Parameters'
     write(unit,*) 'Mirror X, Mirror Y, Mirror Z'
     read(77,*) mirrorx, mirrory, mirrorz
     write(unit,*) mirrorx, mirrory, mirrorz

     read(77,*)
     read(77,*)
     read(77,*)

     !
     !-------------------Special Calculation Data------------------------
     !

     write(unit,*) 'Special Calculation Parameters'
     write(unit,*) 'Use Patch List, Output Source Strengths'
     read(77,*) use_patch_list, output_source_strengths
     write(unit,*) use_patch_list, output_source_strengths

     read(77,*)
     read(77,*)
     read(77,*)

     !
     !-------------------Debug Data------------------------
     !

     write(unit,*) 'Debug Parameters'
     write(unit,*) 'Debug'
     read(77,*) debug
     write(unit,*) debug
     write(unit,*)

     close(77)


     if( use_patch_list ) then

        inquire(FILE = 'fwh3d.list', EXIST = isthere)
        if (isthere) then
           open(UNIT=88, FILE='fwh3d.list', FORM='FORMATTED', STATUS='OLD')
        else
           write(*,*) 'Program failed - Input file fwh3d.list does not exist '
           write(*,*) 'Make use_patch_list .false. to use all patches'
           call mpi_abort(112, mpi_comm_world, ierr)
        endif

        allocate( usable_patches( npatches ) )

        do i = 1, npatches

           read(88, *, end=999) usable_patches(i)
           npatches_used = npatches_used + 1

           if( usable_patches(i) < 1 .or. usable_patches(i) > npatches ) then
              write(*,*) 'Invalid patch.list file '
              call mpi_abort(112, mpi_comm_world, ierr)
           end if

        end do

999     if( npatches_used < 1 .or. npatches_used > npatches ) then
           write(*,*) 'Invalid number of patches in patch.list file '
           call mpi_abort(112, mpi_comm_world, ierr)
        end if
           
     else

        npatches_used = 0

     end if


     floats_array(1)   = tmax    
     floats_array(2)   = tmax_tot
     floats_array(3)   = overlap 
     floats_array(4)   = U1   
     floats_array(5)   = U2   
     floats_array(6)   = U3   
     floats_array(7)   = Mach 
     floats_array(8)   = beta 
     floats_array(9)   = beta2
     floats_array(10)  = ca   
     floats_array(11)  = sa   
     floats_array(12)  = cp   
     floats_array(13)  = sp   


     !-----------------------------------------------------------------

     int_array(1) = npatches  
     int_array(2) = domain    
     int_array(3) = nsamples  
     int_array(4) = freq_min  
     int_array(5) = freq_max  
     int_array(6) = ntblocks  
     int_array(7) = window    
     int_array(8) = nobservers
     int_array(9) = clockwise 

     if( mirrorx ) then
        int_array(11) = 1
     else
        int_array(11) = 0
     end if
     if( mirrory ) then
        int_array(12) = 1
     else
        int_array(12) = 0
     end if
     if( mirrorz ) then
        int_array(13) = 1
     else
        int_array(13) = 0
     end if
     if( use_patch_list ) then
        int_array(14) = 1
     else
        int_array(14) = 0
     end if
     if( output_source_strengths ) then
        int_array(15) = 1
     else
        int_array(15) = 0
     end if

  end if

  call mpi_bcast(int_array, 15, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
  call mpi_bcast(floats_array, 13, MPI_FLOATS, MASTER, MPI_COMM_WORLD, ierr)

  if( myid .ne. MASTER ) then
     tmax     = floats_array(1) 
     tmax_tot = floats_array(2) 
     overlap  = floats_array(3)
     U1    = floats_array(4) 
     U2    = floats_array(5) 
     U3    = floats_array(6) 
     Mach  = floats_array(7) 
     beta  = floats_array(8) 
     beta2 = floats_array(9) 
     ca    = floats_array(10) 
     sa    = floats_array(11) 
     cp    = floats_array(12) 
     sp    = floats_array(13) 

     npatches   = int_array(1)
     domain     = int_array(2)
     nsamples   = int_array(3)
     freq_min   = int_array(4)
     freq_max   = int_array(5)
     ntblocks   = int_array(6)
     window     = int_array(7)
     nobservers = int_array(8)
     clockwise  = int_array(9)

     if( int_array(11) == 1 ) then
        mirrorx = .true.
     else
        mirrorx = .false.
     end if
     if( int_array(12) == 1 ) then
        mirrory = .true.
     else
        mirrory = .false.
     end if
     if( int_array(13) == 1 ) then
        mirrorz = .true.
     else
        mirrorz = .false.
     end if
     if( int_array(14) == 1 ) then
        use_patch_list = .true.
     else
        use_patch_list = .false.
     end if
     if( int_array(15) == 1 ) then
        output_source_strengths = .true.
     else
        output_source_strengths = .false.
     end if

     allocate( xsource(npatches) )
     allocate( ysource(npatches) )
     allocate( zsource(npatches) )

  end if

  call mpi_bcast(xsource, npatches, MPI_FLOATS, MASTER, MPI_COMM_WORLD, ierr)
  call mpi_bcast(ysource, npatches, MPI_FLOATS, MASTER, MPI_COMM_WORLD, ierr)
  call mpi_bcast(zsource, npatches, MPI_FLOATS, MASTER, MPI_COMM_WORLD, ierr)


  return

end subroutine read_input

