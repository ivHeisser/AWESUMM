program dataset
  !
  ! read and write surface data
  !
  implicit none
  real, allocatable, dimension (:,:) :: x,y
  real :: tau0, dtau, rho, u,v,p, fsmach
  integer, allocatable, dimension(:) :: ipts, istart, iend
  integer, allocatable, dimension(:) :: rot_flag
  integer :: i,j,k,idum,jdum,kdum,iunit,ifile, ntau_so_far
  integer :: npatches, ipatch, ntau, itau, ntau_this_file,nfiles, ct
  character (len=60) :: filename,outfile, filename_g, filename_q
  character (len=1) :: reply
  type q_type
     integer :: npts,ntau
     real, pointer, dimension(:,:) :: rho,u,v,p
  end type q_type
  type (q_type), allocatable, dimension(:) :: q,qtemp
  real, allocatable, dimension(:,:) :: qcell
  real, parameter :: gamma=1.4
  integer, parameter :: CCW = 2
  !
  write(6,*) 'Free-stream Mach number?'
  read(5,*) fsmach
  write(6,*) 'Free-stream Mach number = ',fsmach
  write(6,*) 'Number of patches?'
  read(5,*) npatches
  write(6,*) 'Number of patches is:',npatches


  write(6,*) 'Number of time steps?'
  read(5,*) ntau
  write(6,*) 'Number of time steps is:',ntau
  write(6,*) 'start time?'
  read(5,*) tau0
  write(6,*) 'start time is:',tau0
  write(6,*) 'time step increment?'
  read(5,*) dtau
  write(6,*) 'time step increment is:',dtau
!
  write(6,*) 'filename for output?'
  read(5,*) filename
  filename_g = filename(1:len_trim(filename)) // ".g"
  filename_q = filename(1:len_trim(filename)) // ".q"

  write(6,'("Opening: ",2a60)') filename_g, filename_q

  open(UNIT=11, FILE = filename_q, STATUS = 'unknown', &
       form="UNFORMATTED",recl=4)
  open(UNIT=12, FILE = filename_g, STATUS = 'unknown', &
       form="UNFORMATTED")

  write(6,'("For output opened: ",a60)') filename_g, filename_q

!
!
  !start loop through grid patches
  allocate (ipts(npatches),rot_flag(npatches),istart(npatches),iend(npatches))
  do ipatch=1,npatches
     write(6,*) 'filename for grid of patch ',ipatch,'?'
     read(5,*) filename
     open(unit=7,file=filename,form='formatted')
     write(6,*) 'For input opened ',filename
     write(6,'("data in ",a60/" is clockwise(1) or counterclockwise(2)?")') &
          filename
     read(5,*) rot_flag(ipatch)
     if (rot_flag(ipatch) == 1) then
        write(6,'("data in ",a60/" is clockwise")') filename
     elseif (rot_flag(ipatch) == CCW) then
        write(6,'("data in ",a60/" is counterclockwise")') filename
     else
        write(6,*)'Bad input, must be 1 or 2'
        stop
     endif
     !
     read(7,*) ipts(ipatch),jdum,kdum
     write(6,*) 'ipts=',ipts(ipatch)
     write(6,*) 'jdum=',jdum
     write(6,*) 'kdum=',kdum
     write(6,*) 'starting index?'
     read(5,*) istart(ipatch)
     write(6,*) 'starting index is: ',istart(ipatch) 
     write(6,*) 'ending index (0 for all points)?'
     read(5,*) iend(ipatch)
     if (iend(ipatch) == 0) iend(ipatch) = ipts(ipatch)
     write(6,*) 'ending index is:',iend(ipatch)
     !
     !
     if (allocated(x)) deallocate(x,y)
     allocate(x(ipts(ipatch),kdum),y(ipts(ipatch),kdum))
     read(7,*) ((x(i,k),i=1,ipts(ipatch)),k=1,kdum),&
          ((y(i,k),i=1,ipts(ipatch)),k=1,kdum)

     !
     write(12) iend(ipatch)-istart(ipatch)+1
     if (rot_flag(ipatch) == CCW ) then  !counter-clockwise
        write(12) (x(i,1),i=istart(ipatch),iend(ipatch))
        write(12) (y(i,1),i=istart(ipatch),iend(ipatch))
     else !clockwise 
        write(12) (x(i,1),i=iend(ipatch),istart(ipatch),-1)
        write(12) (y(i,1),i=iend(ipatch),istart(ipatch),-1)
     endif
  enddo ! patch loop
  close(7)
  close(12)
  !
  !  set up allocations for data
  !
  allocate (q(npatches),qtemp(npatches))
  !
  !  Open files for time-dependent data
  !
  iunit = 7
  write(6,*)
  write(6,*) 'number of time-files?'
  read(5,*) nfiles
  write(6,*) 'Will use ',nfiles,' source time files for each patch'
  write(6,*) 'Opening data files for different patches'
  do ipatch = 1, npatches
     q%npts = ipts(ipatch)
     q%ntau = ntau
     allocate(q(ipatch)%rho(ipts(ipatch),ntau),q(ipatch)%u(ipts(ipatch),ntau),&
              q(ipatch)%v(ipts(ipatch),ntau), q(ipatch)%p(ipts(ipatch),ntau))
     write(6,*) 'Patch number: ',ipatch
     ntau_so_far = 0
     do ifile = 1,nfiles
        write(6,*) 'Time files #', ifile
        write(6,*) 'Number of steps in file #',ifile,'?'
        read(5,*) ntau_this_file
        write(6,*) 'Number of steps in file #',ifile,' is ',ntau_this_file
        if (ntau_so_far + ntau_this_file> ntau) then 
           write(6,*) 'Sum of number of tau steps from all files exceeds total'
           write(6,*) 'ntau = ',ntau
           write(6,*) 'sum = ',ntau_so_far+ntau_this_file
           stop
        else
           write(6,*) 'current sum of number of tau steps is ',&
                ntau_so_far+ntau_this_file
        endif
        allocate(qtemp(ipatch)%rho(ipts(ipatch),ntau_this_file),&
                 qtemp(ipatch)%u (ipts(ipatch),ntau_this_file),&
                 qtemp(ipatch)%v (ipts(ipatch),ntau_this_file),&
                 qtemp(ipatch)%p  (ipts(ipatch),ntau_this_file))
        write(6,*) 'filename for rho input?'
        read(5,*) filename
        write(6,*) 'filename for rho input is:',filename
        call open_and_check(iunit,ipts(ipatch),ntau_this_file,filename)
        read(iunit,*) qtemp(ipatch)%rho
        close(iunit)

        do idum = istart(ipatch), iend(ipatch)
           if( qtemp(ipatch)%rho(idum,1) < 0.01) then
              write(*,*) 'Rtmp Error ', idum, qtemp(ipatch)%rho(idum,1)
           endif
        end do

        !
        write(6,*) 'filename for rho u_x input?'
        read(5,*) filename
        write(6,*) 'filename for rho u_x input is:',filename
        call open_and_check(iunit,ipts(ipatch),ntau_this_file,filename)
        read(iunit,*) qtemp(ipatch)%u
        close(iunit)
        !
        write(6,*) 'filename for rho u_y input?'
        read(5,*) filename
        write(6,*) 'filename for rho u_y input is:',filename
        call open_and_check(iunit,ipts(ipatch),ntau_this_file,filename)
        read(iunit,*) qtemp(ipatch)%v
        close(iunit)
        !
        write(6,*) 'filename for p input?'
        read(5,*) filename
        write(6,*) 'filename for p input is:',filename
        call open_and_check(iunit,ipts(ipatch),ntau_this_file,filename)
        read(iunit,*) qtemp(ipatch)%p
        close(iunit)

!!$        do idum = istart(ipatch), iend(ipatch)
!!$           if( qtemp(ipatch)%p(idum,1) < 0.5) then
!!$              write(*,*) 'Ptmp Error ', idum, qtemp(ipatch)%p(idum,1)
!!$           endif
!!$        end do

        !
        q(ipatch)%rho(:,ntau_so_far+1:ntau_so_far+ntau_this_file) = &
             qtemp(ipatch)%rho
        q(ipatch)%u(:,ntau_so_far+1:ntau_so_far+ntau_this_file) = &
             qtemp(ipatch)%u
        q(ipatch)%v(:,ntau_so_far+1:ntau_so_far+ntau_this_file) = &
             qtemp(ipatch)%v
        q(ipatch)%p(:,ntau_so_far+1:ntau_so_far+ntau_this_file) = &
             qtemp(ipatch)%p

        deallocate (qtemp(ipatch)%rho, qtemp(ipatch)%u, qtemp(ipatch)%v, &
             qtemp(ipatch)%p )
        ntau_so_far = ntau_so_far + ntau_this_file
     enddo ! end loop over tau files
  enddo !end loop over patches
  !
  !
  !  Set up time-dependent data
  !
  !
  do itau = 1,ntau
     do ipatch = 1,npatches
        do idum=istart(ipatch),iend(ipatch)
           ! take out free-stream mach number effect

           q(ipatch)%u(idum,itau) = q(ipatch)%u(idum,itau) - fsmach

        enddo
     enddo
  enddo

  deallocate(x, y)

  ! write out the data

  write(6,*) 'Writing the output q file'

  ! I am only doing one patch at a time
  ipatch = 1
  write(11) iend(ipatch) - istart(ipatch) + 1, ntau, dtau

  if (rot_flag(ipatch) .eq. CCW) then

     write(11) ((q(ipatch) % rho(i, itau), itau=1,ntau), &
          i=istart(ipatch),iend(ipatch)), &
     ((q(ipatch) % p(i, itau), itau=1,ntau), &
          i=istart(ipatch),iend(ipatch)), &
     ((q(ipatch) % u(i, itau), itau=1,ntau), &
          i=istart(ipatch),iend(ipatch)), &
     ((q(ipatch) % v(i, itau), itau=1,ntau), &
          i=istart(ipatch),iend(ipatch))

  else

     write(11) ((q(ipatch) % rho(i, itau), itau=1,ntau), &
          i=iend(ipatch),istart(ipatch),-1), &
     ((q(ipatch) % p(i, itau), itau=1,ntau), &
          i=iend(ipatch),istart(ipatch),-1), &
     ((q(ipatch) % u(i, itau), itau=1,ntau), &
          i=iend(ipatch),istart(ipatch),-1), &
     ((q(ipatch) % v(i, itau), itau=1,ntau), &
          i=iend(ipatch),istart(ipatch),-1)

  end if


  stop
end program dataset


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine open_and_check(iunit,ipts,ntau,filename)
  implicit none
  integer :: iunit,ipts,ntau,idum,jdum,kdum
  character (len=60) :: filename
!
  open(unit=iunit,file=filename,form='formatted')
  read(iunit,*) idum,kdum
  if (idum/=ipts) then
     write(6,*)'file ',filename,' has idum=',idum
     write(6,*)'dimension should be ',ipts
     stop
  endif
  if (kdum /= ntau) then
     write(6,*)'file ',filename,' has kdum=',kdum
     write(6,*)'dimension should be ',ntau
     stop
  endif
end subroutine open_and_check
