program assemble

  integer npatch, imax, jmax
  real(4), dimension(:,:,:,:), allocatable :: xyz
  real(4), dimension(:,:,:,:), allocatable :: func
  integer, dimension(:), allocatable :: idim, jdim, kdim, nvars
  integer nblocks, block, junk(4)
  character(80) :: id, file_name, name


  write(*,*) "How many blocks to assemble ?"
  read(*,*) nblocks
  
  write(*,*) "What is the part of the file name before the _ ?"
  read(*,*) name
  name = adjustl(name)

  allocate( idim(nblocks) )
  allocate( jdim(nblocks) )
  allocate( kdim(nblocks) )
  allocate( nvars(nblocks) )

  ! Scan the files for block sizes

  do block = 1, nblocks

     write(id, '(I5.5)') block
     id = adjustl(id)
     file_name = name(1:len_trim(name)) // "_" // id(1:len_trim(id)) // ".f"

     open(UNIT=89, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

     read(89) idim(block), jdim(block), kdim(block), nvars(block)

     close(89)

  end do
  

  ! Read the individual grid/func files and write out concatenated versions


  file_name = name(1:len_trim(name)) // ".g"
  open(UNIT=91, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")
  file_name = name(1:len_trim(name)) // ".f"
  open(UNIT=92, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

  write(91) nblocks
  write(92) nblocks

  write(91) (idim(block), jdim(block), kdim(block), block = 1, nblocks)
  write(92) (idim(block), jdim(block), kdim(block), nvars(block), &
       block = 1, nblocks)

  do block = 1, nblocks

     write(id, '(I5.5)') block
     id = adjustl(id)
     file_name = name(1:len_trim(name)) // "_" // id(1:len_trim(id)) // ".g"

     open(UNIT=89, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

     read(89) junk(1:3)

     allocate( xyz(idim(block), jdim(block), kdim(block), 3) )

     read(89) xyz

     write(91) xyz

     deallocate( xyz )

     close(89)



     file_name = name(1:len_trim(name)) // "_" // id(1:len_trim(id)) // ".f"

     open(UNIT=89, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

     read(89) junk(1:4)

     allocate( func(idim(block), jdim(block), kdim(block), nvars(block)) )

     read(89) func

     write(92) func

     deallocate( func )

     close(89)

  end do


  close(91)
  close(92)

  deallocate( idim, jdim, kdim, nvars )
 

end program assemble



