! The format for observers3d.in is
! (number of observers)
! x,y,z,time1,time2
! where x,y,z is the location of the observer and is repeated for 
! each observer. time1 and time2 are the beginning and ending times at
! which the signal should be calculated for each observer location.
!
! The code retime will generate the file newobs.in that will have the largest
! possible time range for each observer. retime reads the same input as
! fwht. See fwht.F90 to get information about the inputs.

program retime
  use patches
  use solver
  use read_patches

  implicit none

  real(8) :: d1, d2, d3, r, time, t1, t2
  FLOATS newtime
  integer obs, i, j, npatch, err
  real(8), parameter :: small = 1.d-3
  logical mirrorx, mirrory, mirrorz

  ! Recalculates the maximum allowable starting and ending times for each 
  ! of the observers in observers3d.in based on the input data to the 
  ! 3D, time domain version of the FWH

  call read_input(mirrorx, mirrory, mirrorz)
  call init_patches()
  call init_solver()
  call init_read_patches(npatches)

  ! Reset the observer times

  xyzt(4,:) = -99999.d0
  xyzt(5,:) = 99999.d0

  do npatch = 1, npatches

     ! Read in the grid

     call read_patch_grid( npatch, err )
     if( err .eq. 0 ) then
        write(*,*) ' Error reading patch # ', npatch,' exiting '
        stop
     end if


     do obs = 1, nobservers

        ! For each observer check the min/max reception times corresponding
        ! to the tau min/max. Do this for each grid point on every patch.
        ! Reset the input start/stop times as necessary.

        do j = 1, jmax
           do i = 1, imax

              call get_time( tmin, time )

              newtime = time+small*abs(time)
              xyzt(4,obs) = max(xyzt(4,obs),  newtime)

              call get_time( tmax, time )

              newtime = time-small*abs(time)
              xyzt(5,obs) = min(xyzt(5,obs), newtime)

           end do
        end do
     end do

     if( mirrorx .or. mirrory .or. mirrorz ) then
        if( mirrorx ) then
           if( abs(U1) < 1.d-5 ) then
              normal_x = - normal_x
              x = - x
           else
              write(*,*) 'Invalid mirroring in x direction with nonzero U1 '
              stop
           end if
        end if

        if( mirrory ) then
           if( abs(U2) < 1.d-5 ) then
              normal_y = - normal_y
              y = - y
           else
              write(*,*) 'Invalid mirroring in y direction with nonzero U2 '
              stop
           end if
        end if

        if( mirrorz ) then
           if( abs(U3) < 1.d-5 ) then
              normal_z = - normal_z
              z = - z
           else
              write(*,*) 'Invalid mirroring in z direction with nonzero U3 '
              stop
           end if
        end if
        

        do obs = 1, nobservers
           
           ! For each observer check the min/max reception times corresponding
           ! to the tau min/max. Do this for each grid point on every patch.
           ! Reset the input start/stop times as necessary.
           
           do j = 1, jmax
              do i = 1, imax
                 
                 call get_time( tmin, time )
                 
                 newtime = time+small*abs(time)
                 xyzt(4,obs) = max(xyzt(4,obs), newtime)
                 
                 call get_time( tmax, time )
                 
                 newtime = time-small*abs(time)
                 xyzt(5,obs) = min(xyzt(5,obs), newtime)
                 
              end do
           end do
        end do
        
     end if

  end do

  write(*,*) 'Done processing data'


  ! Write out a new observers file

  ! format is
  ! LINE 1: number of observers
  ! LINE ?: x, y, z, tmin, tmax
  open(UNIT=81, FILE = "newobs.in", STATUS = 'UNKNOWN', form="FORMATTED")

  ! read the number of points

  write(81,*) nobservers
  do obs = 1, nobservers
     write(81, '(3(E16.8,1x), 2(E13.6,1x))') xyzt(1, obs), &
          xyzt(2, obs), xyzt(3, obs), xyzt(4, obs), xyzt(5, obs)
  end do

  close(81)



  call end_read_patches()
  call cleanup_patches()
  call cleanup_solver()


contains

  subroutine get_time(tau, time)
    implicit none

    FLOATS tau
    real(8) time, ct, st2, re

    if( motion .and. Mach > 0.d0 ) then

       d1 = xyzt(1,obs) - x(i,j)
       d2 = xyzt(2,obs) - y(i,j)
       d3 = xyzt(3,obs) - z(i,j)

       r = sqrt(d1*d1 + d2*d2 + d3*d3)

       if( r < 1.d-6 ) then
          r = 1.d-6
       end if

       ct = (U1 * d1 + U2 * d2 + U3 * d3) / (Mach * r)
       st2 = 1.d0 - ct*ct

       re = r / beta2 * (Mach * ct &
            + sqrt(1.d0 - Mach*Mach * st2))
                   
       time = tau + re ! / Co = 1

    else

       d1 = xyzt(1,obs) - x(i,j) - U1 * tau
       d2 = xyzt(2,obs) - y(i,j) - U2 * tau
       d3 = xyzt(3,obs) - z(i,j) - U3 * tau

       r = sqrt(d1*d1 + d2*d2 + d3*d3)

       time = tau + r

    end if

  end subroutine get_time

end program retime


