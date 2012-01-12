subroutine output( patch_split )
  use solver
  use mympi

  implicit none

  logical patch_split
  integer n, obs
  FLOATS num, Co, Lo, Ro, df, prms
  character(60) file_name, id
  FLOATS, dimension(nsamples,nobservers) :: tmp

  if( patch_split ) then

     ! Collect all of the sums on the MASTER node

     call mpi_reduce(press, tmp, nsamples*nobservers, MPI_FLOATS, MPI_SUM, &
          MASTER, MPI_COMM_WORLD, ierr)

     if( myid .ne. MASTER ) return

     press = tmp

     obs_start = 1
     obs_end = nobservers

  end if

  ! This writes out the frequency data in a normalized format. i.e.
  ! the amplitudes (P^2) are referenced to a 1 Hz bandwidth

  Co = 340.d0
  Lo = 0.09398d0
  Ro = 1.19d0
  df = domega / (2.d0*PI) * Co / Lo

  num = 1.d0/dble(nsamples)
  do obs = obs_start, obs_end

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "w_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = freq_min, freq_max, 2
        write(80,'(5(E20.12))') n/2.d0 * df, &
             num*sqrt(press(n, obs)**2+press(n+1, obs)**2)*Ro*Co**2, &
             atan2(press(n+1,obs), press(n,obs))
     end do
     close(80)

  end do


  ! This writes out the amplitude of the frequency data 
  ! normalized to 1 Hz bandwidths and unnormalized.
  ! Everything is also dimensional on output using c=340.0, L=0.55

!!$    num = 2.d0/dble(nsamples) * dt / 618.18d0
!!$    do obs = 1, nobservers
!!$
!!$       write(id, '(I5)') obs
!!$       id = adjustl(id)
!!$       file_name = "w_" // id(1:len_trim(id)) // ".dat"
!!$       
!!$       open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")
!!$   
!!$       do n = 2, freq_max, 2
!!$          write(80,'(6(E20.12))') (n/2.d0 * domega) * 618.18d0 / (2.d0 * PI), &
!!$               sqrt(num * (press(n, obs)**2 + press(n+1, obs)**2)) &
!!$               * (340.d0**2 * 1.19d0), &
!!$               sqrt(press(n, obs)**2 + press(n+1, obs)**2) / dble(nsamples)
!!$       end do
!!$       close(80)
!!$
!!$    end do


  ! This writes out the time vs p files

  num = 1.d0/dble(nsamples)
  do obs = obs_start, obs_end
     prms = 0.d0

     ! Take the inverse fft to get back to the time domain
     call rfftb(nsamples, press(1, obs), fftcoeff)

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "t_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = 1, nsamples
        write(80,'(2(E20.12))') (n-1.d0) * dt, press(n, obs) * num
        prms = prms + (num*press(n,obs))**2
     end do
     close(80)

     prms = sqrt(prms/nsamples)
     write(*,*) 'Obs = ', obs, ' Prms = ', prms

  end do


end subroutine output

