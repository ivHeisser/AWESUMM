subroutine output()

  use patches
  use solver

  implicit none

  integer n, obs
  FLOATS num
  character(60) file_name, id
  real :: xlen, density, speed

  ! This writes out the frequency data in an unnormalized format. i.e.
  ! the amplitudes depend on the bandwith.

!!$    num = 1.d0/dble(nsamples)
!!$    do obs = 1, nobservers
!!$
!!$       write(id, '(I5)') obs
!!$       id = adjustl(id)
!!$       file_name = "w_" // id(1:len_trim(id)) // ".dat"
!!$       
!!$       open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")
!!$   
!!$       do n = 2, freq_max, 2
!!$          write(80,'(5(E20.12))') n/2.d0 * domega, press(n, obs)*num, &
!!$               press(n+1, obs)*num, &
!!$               num * sqrt(press(n, obs)**2 + press(n+1, obs)**2), &
!!$               atan2(press(n+1,obs), press(n,obs))
!!$       end do
!!$       close(80)
!!$
!!$    end do


  ! This writes out the amplitude of the frequency data 
  ! normalized to 1 Hz bandwidths and unnormalized.
  ! Everything is also dimensional on output using:
  ! c=340.0 m/s
  ! L=0.55 m
  ! rho = 1.19 kg/m^3
  speed = 340.0
  xlen = 0.55
  density = 1.19

  num = 2.d0/dble(nsamples) * dt / (speed/xlen)
  do obs = 1, nobservers

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "w_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = 2, freq_max, 2
        write(80,'(6(E20.12))') &
             (n/2.d0 * domega) * (speed/xlen) / (2.d0 * PI), &
             sqrt(num * (press(n, obs)**2 + press(n+1, obs)**2)) &
             * (speed**2 * density), &
             sqrt(press(n, obs)**2 + press(n+1, obs)**2) / dble(nsamples)
     end do
     close(80)

  end do


  ! This writes out the time vs p files

  num = 1.d0/dble(nsamples)
  do obs = 1, nobservers

     ! Take the inverse fft to get back to the time domain
     call rfftb(nsamples, press(1, obs), fftcoeff)

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "t_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     do n = 1, nsamples
        write(80,'(2(E20.12))') (n-1.d0) * dt, press(n, obs) * num
     end do
     close(80)

  end do


end subroutine output

