module read_patches

  integer blocks, block
  integer current_grid
  integer current_q
  integer pts_tot
  integer, dimension(:), allocatable :: idim, jdim, kdim

contains

  subroutine init_read_patches(npatches)
    use mympi

    implicit none

    integer npatches
    integer n
    character(60) file_name, id

    current_grid = 1
    current_q = 1
    pts_tot = 0

    ! Allocate space for the arrays containing the grid sizes

    allocate( idim(npatches) )
    allocate( jdim(npatches) )
    allocate( kdim(npatches) )

    ! Read the top of each of the input files to get the grid sizes

    if( myid == MASTER ) then

       do n = 1, npatches

          write(id, '(I5.5)') n
          id = adjustl(id)
          file_name = "fwh2d_" // id(1:len_trim(id)) // ".g"

          open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', &
               form="UNFORMATTED")
       
          read(80) idim(n)
          jdim(n) = 3
          kdim(n) = 1
          
          pts_tot = pts_tot + idim(n) * jdim(n) * kdim(n)

          close(80)
       end do

    end if

    call mpi_bcast(idim, npatches, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
    call mpi_bcast(jdim, npatches, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
    call mpi_bcast(kdim, npatches, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
    call mpi_bcast(pts_tot, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)

  end subroutine init_read_patches


  subroutine end_read_patches()
    
    implicit none

    deallocate( idim, jdim, kdim )

  end subroutine end_read_patches

end module read_patches
