module read_patches

  integer blocks, block
  integer current_grid
  integer current_q
  integer, dimension(:), allocatable :: idim, jdim, kdim

contains

  subroutine init_read_patches(npatches)
!    use patches

    implicit none

    integer npatches
    integer nb, nn
    real(4) dtau, junk

    open(UNIT=80, FILE = 'fwh3d.g', STATUS = 'OLD', form="FORMATTED")

    read(80,*) blocks
    allocate( idim(blocks), jdim(blocks), kdim(blocks) )
    read(80,*) (idim(block), jdim(block), kdim(block), block=1,blocks)

    current_grid = 1
    current_q = 1

!!$    open(UNIT=90, FILE = 'fwh3d.q', STATUS = 'OLD', form="FORMATTED")
!!$
!!$    read(90,*) nn
!!$
!!$    if( nb .ne. blocks ) then
!!$       write(*,*) 'The number of patches in the .g and .q files are different'
!!$       stop
!!$    end if
!!$
!!$    read(90,*) ((idim(block), jdim(block)), block=1,blocks)
!!$    read(90, *) nn, dtau, junk, junk
!!$    
!!$    if( nn .ne. ntimes ) then
!!$       write(*,*) 'Error in q file for patch ', npatch, &
!!$            nn, ntimes
!!$       stop
!!$    end if

  end subroutine init_read_patches

  subroutine end_read_patches()
    
    implicit none

    deallocate( idim, jdim )

    close(80)
!!$    close(90)

  end subroutine end_read_patches

end module read_patches
