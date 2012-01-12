subroutine output( patch_split )
  use solver
  use mympi

  implicit none

  logical patch_split
  integer n, i, obs
  FLOATS num, domega, dt, Co, Lo, Ro, p_avg
  FLOATS prms, prms_freq, Gpp
  character(80) file_name, id
  FLOATS, dimension(nout,nobservers) :: tmp
  FLOATS sum_win_coeff       ! Window factor - the sum of the window coef^2
  FLOATS, allocatable, dimension(:) :: window_coeff 

  ! FFT coeffs

  FLOATS, dimension(:), allocatable :: fftcoeff


  ! If the number of patches is a subset, we need to collect and sum
  ! the pressure data


  if( patch_split ) then

     ! Collect all of the sums on the MASTER node

     call mpi_reduce(press, tmp, nout*nobservers, MPI_FLOATS, MPI_SUM, &
          MASTER, MPI_COMM_WORLD, ierr)

     if( myid .ne. MASTER ) return

     press = tmp

     obs_start = 1
     obs_end = nobservers

  end if

  ! Initialize fft coeff array

  allocate( fftcoeff( nout * 2 + 16 ) )
  call rffti(nout,fftcoeff)


  ! This writes out the time vs p files

  do obs = obs_start, obs_end

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "t_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     dt = (xyzt(5,obs) - xyzt(4,obs)) / (nout - UNITY)

     do n = 1, nout
        write(80,'(2(E20.12))') xyzt(4,obs)+(n-UNITY)*dt, press(n, obs)
     end do
     close(80)

  end do

  ! Allocate the window coefficients

  allocate( window_coeff(nout) )

  if(window <= 0 .or. window > 3) then      !Rectangular window
     do i=1,nout
        window_coeff(i)=UNITY
     enddo
  endif

  if(window == 1) then                      !Hanning window
     do i=1,nout
        window_coeff(i)=0.5d0-0.5d0*cos(2.0*PI*dble(i-1)/dble(nout))
     enddo
  endif

  if(window == 2) then                      !Hamming window
     do i=1,nout
        window_coeff(i)=0.54d0-0.46d0*cos(2.0*PI*dble(i-1) &
             / dble(nout))
     enddo
  endif

  if(window == 3) then                      !Hanning on ends, boxcar middle
     do i=1,nout
        window_coeff(i) = UNITY
     enddo
     do i=1,nout/8
        window_coeff(i)=0.5d0-0.5d0*cos(8.0*PI*dble(i-1)/dble(nout))
     enddo
     do i=2,nout/8
        window_coeff(nout-i+2) = window_coeff(i)
     enddo
  endif

  ! Calculate the correction factor for using a window

  sum_win_coeff = 0.e0
  do i = 1, nout
     sum_win_coeff = sum_win_coeff + window_coeff(i)**2
  enddo
  sum_win_coeff = sqrt(sum_win_coeff / dble(nout))


  ! Put the scaling factor sum_win_coeff into the window coefficients

  window_coeff = window_coeff / sum_win_coeff


  num = UNITY/dble(nout*nout)

  do obs = obs_start, obs_end
     p_avg = 0.d0
     do n = 1, nout
        p_avg = p_avg + press(n,obs)
     end do
     
     p_avg = p_avg / dble(nout)
     
     prms = 0.d0
     do n = 1, nout
        press(n,obs) = (press(n,obs) - p_avg) * window_coeff(n)
        prms = prms + press(n,obs)**2
     end do
     
     prms = sqrt(prms/nout)

     ! This writes out the frequency data in an unnormalized format. i.e.
     ! the amplitudes depend on the bandwith. The data are dimensionless.
     ! The one-sided autospectra (Gpp) of the pressure and the phase 
     ! are written out. The summation of Gpp = mean square pressure.
     
     domega = 2.d0 * PI / (xyzt(5,obs) - xyzt(4,obs))

     ! Take the forward fft
     call rfftf(nout, press(1, obs), fftcoeff)

     write(id, '(I5)') obs
     id = adjustl(id)
     file_name = "w_" // id(1:len_trim(id)) // ".dat"

     open(UNIT=80, FILE = file_name, STATUS = 'UNKNOWN', form="FORMATTED")

     prms_freq = 0.d0
     do n = 2, nout-1, 2
        Gpp = 2.d0 * num * (press(n, obs)**2 + press(n+1, obs)**2)
        write(80,'(3(E20.12))') n/2.d0 * domega, &
             Gpp, atan2(press(n+1,obs), press(n,obs))

        prms_freq = prms_freq + Gpp
     end do
     close(80)

     prms_freq = sqrt(prms_freq)

     write(*,*) 'Obs = ', obs, ' Prms = ', prms, prms_freq     

  end do


  deallocate( fftcoeff )
  deallocate( window_coeff )

end subroutine output

