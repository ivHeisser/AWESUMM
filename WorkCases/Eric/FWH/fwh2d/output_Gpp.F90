subroutine output()
  use patches
  use solver

  implicit none

  integer n, obs
  FLOATS num, prms, prms_freq, Gpp
  character(60) file_name, id

  ! This writes out the frequency data in an unnormalized format. i.e.
  ! the amplitudes depend on the bandwith. The data are dimensionless.
  ! The one-sided autospectra (Gpp) of the pressure and the phase 
  ! are written out. The summation of Gpp = mean square pressure.

  num = 1.d0/dble(nsamples)
  do obs = 1, nobservers

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "w_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     prms_freq = 0.d0
     do n = 2, freq_max, 2
        Gpp = 2.d0 * num * num * (press(n, obs)**2 + press(n+1, obs)**2)
        write(80,'(3(E20.12))') n/2.d0 * domega, &
             Gpp, atan2(press(n+1,obs), press(n,obs))
        prms_freq = prms_freq +  Gpp
     end do
     close(80)

     prms_freq = sqrt(prms_freq)

     ! This writes out the time vs p files

     ! Take the inverse fft to get back to the time domain
     call rfftb(nsamples, press(1, obs), fftcoeff)

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "t_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     prms = 0.d0
     do n = 1, nsamples
        write(80,'(2(E20.12))') (n-1.d0) * dt, press(n, obs) * num
        prms = prms + (press(n, obs) * num)**2
     end do
     close(80)

     prms = sqrt(prms / nsamples)

     write(*,*) 'Prms = ', prms, prms_freq

  end do


end subroutine output
