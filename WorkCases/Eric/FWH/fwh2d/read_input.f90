subroutine read_input()

  use patches
  use solver

  implicit none

  integer unit, i, npatches_new
  logical isthere

  inquire(FILE = 'fwh2d.in', EXIST = isthere)
  if (isthere) then
     open(UNIT=77, FILE='fwh2d.in', FORM='FORMATTED', STATUS='OLD')
  else
     write(*,*) 'Program failed -- Input file fwh2d.in does not exist '
     stop
  endif

  unit = 6

  read(77,*)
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

  write(unit,*) 'Source Parameters'
  write(unit,*) 'Clockwise (-1->ccw, 0->use source, 1->cw, 2->read fwh2d.orient)'
  read(77,*) clockwise
  write(unit,*) clockwise
  read(77,*) 
  write(unit,*) 'X REPEATED FOR EACH PATCH'
  if( clockwise == 0 ) then
     read(77,*) (xsource(i), i = 1, npatches)
     write(unit,*) (xsource(i), i = 1, npatches)
  else
     xsource = 0
     ysource = 0
     if( clockwise == 2 ) then
        inquire(FILE = 'fwh2d.orient', EXIST = isthere)
        if (isthere) then
           open(UNIT=78, FILE='fwh2d.orient', FORM='FORMATTED', STATUS='OLD')
        else
           write(*,*) 'Program failed - Input file fwh2d.orient DNE '
           stop
        endif
        read(78,*) npatches_new
        if( npatches_new < npatches ) then
           write(*,*) 'Failure: fwh2d.orient patch count incorrect ', &
                npatches, npatches_new
           stop
        end if
        read(78,*) (ysource(i), xsource(i), i = 1, npatches)
     end if

     read(77,*)
  end if

  read(77,*)
  write(unit,*) 'Y REPEATED FOR EACH PATCH'
  if( clockwise == 0 ) then
     read(77,*) (ysource(i), i = 1, npatches)
     write(unit,*) (ysource(i), i = 1, npatches)
  else
     read(77,*)
     ysource = 0.d0
  end if

  read(77,*)
  read(77,*) 
  read(77,*) 

  !
  !-------------------Mean Flow------------------------------------------------
  !
  write(unit,*) 'Mean Flow Parameters'
  write(unit,*) 'U, V'
  read(77,*) U1, U2
  write(unit,*) U1, U2

  read(77,*)
  read(77,*) 
  read(77,*) 

  !
  !-------------------Debug------------------------------------------------
  !
  write(unit,*) 'Debug Parameters'
  write(unit,*) 'Debug'
  read(77,*) debug
  write(unit,*) debug
  write(unit,*)

  read(77,*)
  read(77,*) 
  read(77,*) 

  !
  !-------------------Special Calculation Data------------------------
  !

  write(unit,*) 'Special Calculation Parameters'
  write(unit,*) 'Use Patch List'
  read(77,*) use_patch_list
  write(unit,*) use_patch_list

  allocate( usable_patches( npatches ) )

  if( use_patch_list ) then

     inquire(FILE = 'fwh2d.list', EXIST = isthere)
     if (isthere) then
        open(UNIT=88, FILE='fwh2d.list', FORM='FORMATTED', STATUS='OLD')
     else
        write(*,*) 'Program failed - Input file fwh2d.list does not exist '
        write(*,*) 'Make use_patch_list .false. to use all patches'
        stop
     endif

     do i = 1, npatches

        read(88, *, end=999) usable_patches(i)
        npatches_used = npatches_used + 1

        if( usable_patches(i) < 1 .or. usable_patches(i) > npatches ) then
           write(*,*) 'Invalid patch list file '
           stop
        end if

     end do

999  if( npatches_used < 1 .or. npatches_used > npatches ) then
        write(*,*) 'Invalid number of patches in fwh2d.list file '
        stop
     end if

  else

     npatches_used = npatches
     do i = 1, npatches
        usable_patches(i) = i
     end do

  end if

  close(77)

  return

end subroutine read_input

