module MYMPI

  implicit none

#include "mpif.h"
! include './mpif90.h'

  integer, parameter :: MASTER = 0

  integer ierr, status(MPI_STATUS_SIZE)
  integer num_tasks, myid
  integer msgtype, task

  save

  contains

    subroutine get_id_info()

      implicit none

      ! Fetch our MPI environment characteristics

      call mpi_init( ierr )
      call mpi_comm_rank( MPI_COMM_WORLD, myid, ierr )
      call mpi_comm_size( MPI_COMM_WORLD, num_tasks, ierr )


      write(*,*) 'GET ', myid, ' of ', num_tasks

    end subroutine get_id_info


end module MYMPI



