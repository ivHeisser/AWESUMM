module patches

  implicit none

  FLOATS, parameter :: PI = 3.1415926535897932384626433832795d0
  FLOATS, parameter :: gamma = 1.4d0
  FLOATS, parameter :: RHOo = 1.d0
  FLOATS, parameter :: Po = 1.d0/gamma

  logical solid_surface          ! F=>flow through, T=>solid surface
  integer npatches               ! number of patches
  integer nsamples               ! number of input temporal samples per point
  integer nout                   ! number of output temporal samples per point
   
  FLOATS tmin                    ! Starting time for all input samples 
  FLOATS tmax                    ! Ending time for all input samples 
  FLOATS dtau                    ! delta time between input samples

  integer clockwise              ! if clockwise = -1, data is ccw, 1->cw,
                                 ! and 0 means use the source locations.
                                 ! 2 means use the sign of xsource.
                                 ! 3 means read the file fwht.orient into
                                 ! xsource and then act like 2

  FLOATS U1, U2, U3              ! Surface Velocity (1=x, 2=y, 3=z)
  FLOATS Mach                    ! Mach = mach number of the mean flow
  FLOATS beta2                   ! square of Prandtl-Glauert factor, (1-M^2)
  logical motion                 ! .true. => observers move with surface

  FLOATS, allocatable, dimension(:) :: xsource, ysource, zsource
                                 ! location of the source 
                                 ! used to calculate the outward normal


  integer imax, jmax             ! number of spatial points in the patch

  ! xyz is imax * jmax * 2 (x is 1 and y is 2 and z is 3)

  FLOATS, dimension(:,:,:), allocatable, target :: xyz

  ! Data for the thickness and loading components Lx, Ly, Lz, thick
  ! AND Lx_t, Ly_t, Lz_t, thick_t in (:,5:8,:,:)
  FLOATS, dimension(:,:,:,:), allocatable, target :: source
  FLOATS, dimension(:,:,:), pointer :: thick
  FLOATS, allocatable, dimension(:,:) :: normal_x, normal_y, normal_z

  ! Convenience pointers
  FLOATS, dimension(:,:), pointer :: x, y, z
  FLOATS, dimension(:,:,:), pointer :: rho, p, u, v, w
  FLOATS, dimension(:,:,:), pointer :: Lx, Ly, Lz
  FLOATS, dimension(:,:,:), pointer :: Lx_t, Ly_t, Lz_t, thick_t
  FLOATS, dimension(:,:,:), pointer :: pp_t, pp  

  ! q nsamples x 5 x imax x jmax 
  ! q(:,1,:,:) is total rho
  ! q(:,2,:,:) is total p
  ! q(:,3,:,:) is total u
  ! q(:,4,:,:) is total v
  ! q(:,5,:,:) is total w

  ! q points at source
  FLOATS, dimension(:,:,:,:), pointer :: q

  save


contains


  subroutine init_patches()
    use read_patches

    implicit none

    integer npatch, i

    ! Calulate dtau

    dtau = (tmax - tmin) / dble(nsamples - 1.d0)


  end subroutine init_patches




  subroutine time_domain_penetrable( npatch )
    ! Calculates the frequency domain versions of the forcing terms in the 
    ! 3D Ffowcs Williams and Hawkings eqn from time histories of the 
    ! rho, p, u, v. npatch is the number of the patch that is processed.

    use read_patches

    implicit none

    integer npatch

    integer i, j, n, err
    FLOATS u_n, Um_n, a, b, c, norm, dir, pprime, rprime, num
    FLOATS area
    FLOATS, allocatable, dimension(:,:) :: normal_x, normal_y, normal_z
    FLOATS, allocatable, dimension(:,:,:), target :: metrics
    FLOATS, dimension(:,:), pointer :: x_xi, y_xi, z_xi, x_eta, y_eta, z_eta
    FLOATS, parameter :: unity = 1.d0
    FLOATS L1, L2, L3, thickness
    character*60 file_name, id

    ! Variables
    ! u_n = u dot n where u is the flow velocity vector and n the unit normal
    ! Um_n = U dot n where U is the mean velocity vector and n the unit normal
    ! a,b,c  = temp storage
    ! norm = magnitude of the normal vector
    ! s0 = distance along the space curve
    ! dir = direction - used when an interior pt is specified
    ! pprime = p' = p - Po
    ! rprime = rho' = rho - RHOo
    ! normal_x, normal_y, normal_z = unit normals at each grid point
    ! metrics = grid metrics. metrics(:,:,1) is dx/dxi ... 
    ! metrics(:,:,6) = dz/deta

    ! Allocate the metrics

    allocate( metrics(imax, jmax, 6) )

    call assign_pointers( npatch )

    call get_metrics(xyz, metrics, imax, jmax)
    x_xi  => metrics(:,:,1)
    x_eta => metrics(:,:,2)
    y_xi  => metrics(:,:,3)
    y_eta => metrics(:,:,4)
    z_xi  => metrics(:,:,5)
    z_eta => metrics(:,:,6)

    allocate( normal_x(imax, jmax), normal_y(imax, jmax) )
    allocate( normal_z(imax, jmax) )

    do j = 1, jmax
       do i = 1, imax

          ! Calculate the normals using 
          ! dn = (x_xi, y_xi, z_xi) x (x_eta, y_eta, z_eta)

          normal_x(i,j) = y_xi(i,j) * z_eta(i,j) - y_eta(i,j) * z_xi(i,j)
          normal_y(i,j) = - x_xi(i,j) * z_eta(i,j) + x_eta(i,j) * z_xi(i,j)
          normal_z(i,j) = x_xi(i,j) * y_eta(i,j) - x_eta(i,j) * y_xi(i,j)

          area = sqrt(normal_x(i,j)**2 + normal_y(i,j)**2 &
               + normal_z(i,j)**2)


          ! Make it a unit normal

          normal_x(i,j) = normal_x(i,j) / area
          normal_y(i,j) = normal_y(i,j) / area
          normal_z(i,j) = normal_z(i,j) / area


          ! Make sure we have an outward pointing normal

          if ( clockwise == 0 ) then
             ! Use the input source locations
             
             dir =  (x(i,j) - xsource(npatch)) * normal_x(i,j) &
                  + (y(i,j) - ysource(npatch)) * normal_y(i,j) &
                  + (z(i,j) - zsource(npatch)) * normal_z(i,j)

             if( abs(dir) .lt. 1.d-7 ) then
                dir = 1.d-2
                write(50,*) npatch, i, j, x(i,j), y(i,j), z(i,j)
                write(51,*) npatch, i, j, normal_x(i,j), normal_y(i,j), &
                     normal_z(i,j)
                write(52,*) npatch, i, j, x(i,j), x(i+1,j+1)
                write(53,*) npatch, i, j, y(i,j), y(i+1,j+1)
                write(54,*) npatch, i, j, z(i,j), z(i+1,j+1)
             end if

             dir = dir / abs(dir)


             normal_x(i,j) = dir * normal_x(i,j)
             normal_y(i,j) = dir * normal_y(i,j)
             normal_z(i,j) = dir * normal_z(i,j)
          else if( clockwise == 1 ) then
             ! Input data ordering produces incorrect normals
             normal_x(i,j) = - normal_x(i,j)
             normal_y(i,j) = - normal_y(i,j)
             normal_z(i,j) = - normal_z(i,j)
          else if( clockwise == -1 ) then
             ! Input data ordering produces correct normals

          else 
             ! Determine whether clockwise by sign of xsource
             normal_x(i,j) = -normal_x(i,j) * sign(unity, xsource(npatch))
             normal_y(i,j) = -normal_y(i,j) * sign(unity, xsource(npatch))
             normal_z(i,j) = -normal_z(i,j) * sign(unity, xsource(npatch))
          end if

       end do
    end do

!    write(*,*) 'NPATCH ', npatch, normal_x(1,1), normal_y(1,1), normal_z(1,1)

    if( npatch < 0 ) then

       write(id, '(I5.5)') npatch
       id = adjustl(id)
       file_name = "n_" // id(1:len_trim(id)) // ".g"

       open(UNIT=60, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

       write(60) imax, jmax, 1
       write(60) xyz
       
       close(60)

       write(id, '(I5.5)') npatch
       id = adjustl(id)
       file_name = "n_" // id(1:len_trim(id)) // ".f"

       open(UNIT=60, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

       write(60) imax, jmax, 1, 9
       write(60) normal_x, normal_y, normal_z, metrics
       
       close(60)

    end if

    ! deallocate the metrics

    deallocate( metrics)

    ! Read in the flow variables

    call read_patch( npatch, nsamples, err )
    if( err == 0 ) then
       write(*,*) 'Error reading q from patch ', npatch
       stop
    end if


    ! Loop over all of the points in space
    do j = 1, jmax
       do i = 1, imax

          ! Normal component of the mean velocity
          Um_n = U1 * normal_x(i,j) + U2 * normal_y(i,j) &
               + U3 * normal_z(i,j)

          ! Loop over each of the times
          do n = 1, nsamples


             pprime = p(n,i,j) - Po
             rprime = rho(n,i,j) - RHOo
             
             ! Normal component of the flow velocity
             u_n = u(n,i,j) * normal_x(i,j) + v(n,i,j) * normal_y(i,j) &
                  + w(n,i,j) * normal_z(i,j)
             
             L1 = rho(n,i,j) * u(n,i,j) * (u_n - Um_n) &
                  + pprime * normal_x(i,j)
             L2 = rho(n,i,j) * v(n,i,j) * (u_n - Um_n) &
                  + pprime * normal_y(i,j)
             L3 = rho(n,i,j) * w(n,i,j) * (u_n - Um_n) &
                  + pprime * normal_z(i,j)
             
             thickness = rho(n,i,j) * u_n - rprime * Um_n


             ! LINEARIZED, NO FLOW
             
!!$             L1 = pprime * normal_x(i,j)
!!$             L2 = pprime * normal_y(i,j)
!!$             L3 = pprime * normal_z(i,j)
!!$
!!$             thickness = RHOo * u_n



             Lx(n,i,j) = L1
             Ly(n,i,j) = L2
             Lz(n,i,j) = L3
             
             thick(n,i,j) = thickness

             ! Write out the time history of the forcing functions and p at
             ! Every 10th grid point in i at the mid j

!!$             if( i<5 .and. j == 20 ) then
!!$                write(200+i,'(10(1x,E15.9))') &
!!$                     (n-1.d0) * dtau, Lx(n,i,j), Ly(n,i,j), Lz(n,i,j), &
!!$                     thick(n,i,j),pprime,u(n,i,j),v(n,i,j), w(n,i,j), rprime
!!$             end if

!!$             if (mod(i,40) .eq. 1 .and. j == 1) then
!!$                write(201+200*(npatch-1)+i/10,'(10(1x,E15.9))') &
!!$                     (n-1.d0) * dtau, Lx(n,i,j), Ly(n,i,j), Lz(n,i,j), &
!!$                     thick(n,i,j),pprime,u(n,i,j),v(n,i,j), w(n,i,j), rprime
!!$             end if

!!$             if (mod(i,40) .eq. 1 .and. j == 1) then
!!$                write(301+200*(npatch-1)+i/10,'(10(1x,E15.9))') &
!!$                     (n-1.d0) * dtau, u_n, Um_n, rho(n,i,j), v(n,i,j), &
!!$                     normal_x(i,j),normal_y(i,j),normal_z(i,j)
!!$             end if
!!$

          end do ! nsamples

       end do ! imax
    end do ! jmax

    ! Take time derivatives of the variables

    call get_time_derivs(source, 8, nsamples, imax, jmax, dtau, &
         npatch)

    deallocate( normal_x, normal_y, normal_z )

  end subroutine time_domain_penetrable


  subroutine time_domain_solid( npatch )
    ! Calculates the frequency domain versions of the forcing terms in the 
    ! 3D Ffowcs Williams and Hawkings eqn from time histories of the 
    ! rho, p, u, v. npatch is the number of the patch that is processed.

    use read_patches

    implicit none

    integer npatch

    integer i, j, n, err
    FLOATS u_n, Um_n, a, b, c, norm, dir, num
    FLOATS area
    FLOATS, allocatable, dimension(:,:,:), target :: metrics
    FLOATS, dimension(:,:), pointer :: x_xi, y_xi, z_xi, x_eta, y_eta, z_eta
    FLOATS, parameter :: unity = 1.d0
    character*60 file_name, id

    ! Variables
    ! u_n = u dot n where u is the flow velocity vector and n the unit normal
    ! Um_n = U dot n where U is the mean velocity vector and n the unit normal
    ! a,b,c  = temp storage
    ! norm = magnitude of the normal vector
    ! s0 = distance along the space curve
    ! dir = direction - used when an interior pt is specified
    ! pp = p' = p - Po
    ! normal_x, normal_y, normal_z = unit normals at each grid point
    ! metrics = grid metrics. metrics(:,:,1) is dx/dxi ... 
    ! metrics(:,:,6) = dz/deta

    ! Allocate the metrics

    allocate( metrics(imax, jmax, 6) )

    call assign_pointers( npatch )

    call get_metrics(xyz, metrics, imax, jmax)
    x_xi  => metrics(:,:,1)
    x_eta => metrics(:,:,2)
    y_xi  => metrics(:,:,3)
    y_eta => metrics(:,:,4)
    z_xi  => metrics(:,:,5)
    z_eta => metrics(:,:,6)

    do j = 1, jmax
       do i = 1, imax

          ! Calculate the normals using 
          ! dn = (x_xi, y_xi, z_xi) x (x_eta, y_eta, z_eta)

          normal_x(i,j) = y_xi(i,j) * z_eta(i,j) - y_eta(i,j) * z_xi(i,j)
          normal_y(i,j) = - x_xi(i,j) * z_eta(i,j) + x_eta(i,j) * z_xi(i,j)
          normal_z(i,j) = x_xi(i,j) * y_eta(i,j) - x_eta(i,j) * y_xi(i,j)

          area = sqrt(normal_x(i,j)**2 + normal_y(i,j)**2 &
               + normal_z(i,j)**2)


          ! Make it a unit normal

          normal_x(i,j) = normal_x(i,j) / area
          normal_y(i,j) = normal_y(i,j) / area
          normal_z(i,j) = normal_z(i,j) / area


          ! Make sure we have an outward pointing normal

          if ( clockwise == 0 ) then
             ! Use the input source locations
             
             dir =  (x(i,j) - xsource(npatch)) * normal_x(i,j) &
                  + (y(i,j) - ysource(npatch)) * normal_y(i,j) &
                  + (z(i,j) - zsource(npatch)) * normal_z(i,j)

             if( abs(dir) .lt. 1.d-7 ) then
                dir = 1.d-2
                write(50,*) npatch, i, j, x(i,j), y(i,j), z(i,j)
                write(51,*) npatch, i, j, normal_x(i,j), normal_y(i,j), &
                     normal_z(i,j)
                write(52,*) npatch, i, j, x(i,j), x(i+1,j+1)
                write(53,*) npatch, i, j, y(i,j), y(i+1,j+1)
                write(54,*) npatch, i, j, z(i,j), z(i+1,j+1)
             end if

             dir = dir / abs(dir)


             normal_x(i,j) = dir * normal_x(i,j)
             normal_y(i,j) = dir * normal_y(i,j)
             normal_z(i,j) = dir * normal_z(i,j)
          else if( clockwise == 1 ) then
             ! Input data ordering produces incorrect normals
             normal_x(i,j) = - normal_x(i,j)
             normal_y(i,j) = - normal_y(i,j)
             normal_z(i,j) = - normal_z(i,j)
          else if( clockwise == -1 ) then
             ! Input data ordering produces correct normals

          else 
             ! Determine whether clockwise by sign of xsource
             normal_x(i,j) = -normal_x(i,j) * sign(unity, xsource(npatch))
             normal_y(i,j) = -normal_y(i,j) * sign(unity, xsource(npatch))
             normal_z(i,j) = -normal_z(i,j) * sign(unity, xsource(npatch))
          end if

       end do
    end do

!    write(*,*) 'NPATCH ', npatch, normal_x(1,1), normal_y(1,1), normal_z(1,1)

    if( npatch < 0 ) then

       write(id, '(I5.5)') npatch
       id = adjustl(id)
       file_name = "n_" // id(1:len_trim(id)) // ".g"

       open(UNIT=60, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

       write(60) imax, jmax, 1
       write(60) xyz
       
       close(60)

       write(id, '(I5.5)') npatch
       id = adjustl(id)
       file_name = "n_" // id(1:len_trim(id)) // ".f"

       open(UNIT=60, FILE = file_name, STATUS = 'UNKNOWN', form="UNFORMATTED")

       write(60) imax, jmax, 1, 9
       write(60) normal_x, normal_y, normal_z, metrics
       
       close(60)

    end if

    ! deallocate the metrics

    deallocate( metrics)

    ! Read in the flow variables

    call read_patch( npatch, nsamples, err )
    if( err == 0 ) then
       write(*,*) 'Error reading q from patch ', npatch
       stop
    end if



    ! Loop over all of the points in space
    do j = 1, jmax
       do i = 1, imax

          ! Normal component of the mean velocity
          Um_n = U1 * normal_x(i,j) + U2 * normal_y(i,j) &
               + U3 * normal_z(i,j)

          thick(1,i,j) = RHOo * Um_n

          ! Loop over each of the times
          do n = 1, nsamples

             p(n,i,j) = p(n,i,j) - Po

          end do ! nsamples

       end do ! imax
    end do ! jmax

    ! Take time derivatives of the variables

    call get_time_derivs(source, 2, nsamples, imax, jmax, dtau, &
         npatch)

  end subroutine time_domain_solid


  subroutine assign_pointers( npatch )

    implicit none

    integer npatch

    x => xyz(:,:,1)
    y => xyz(:,:,2)
    z => xyz(:,:,3)

    if( solid_surface ) then

       q => source

       p => q(:,1,:,:)
       
       pp => source(:,1,:,:)
       pp_t => source(:,2,:,:)

    else

       q => source

       rho => q(:,1,:,:)
       p => q(:,2,:,:)
       u => q(:,3,:,:)
       v => q(:,4,:,:)
       w => q(:,5,:,:)

       Lx => source(:,1,:,:)
       Ly => source(:,2,:,:)
       Lz => source(:,3,:,:)
       thick => source(:,4,:,:)

       Lx_t => source(:,5,:,:)
       Ly_t => source(:,6,:,:)
       Lz_t => source(:,7,:,:)
       thick_t => source(:,8,:,:)

    end if

  end subroutine assign_pointers


  subroutine cleanup_patches( )

    implicit none

    integer npatch

    if(allocated(source)) deallocate( source )

    if(allocated( xsource )) deallocate( xsource )
    if(allocated( ysource )) deallocate( ysource )
    if(allocated( zsource )) deallocate( zsource )

    if(allocated( xyz)) deallocate( xyz )

    if( solid_surface ) then

       if(allocated(normal_x)) deallocate( normal_x )
       if(allocated(normal_y)) deallocate( normal_y )
       if(allocated(normal_z)) deallocate( normal_z )
       
       if(associated(thick)) deallocate( thick )

    end if

  end subroutine cleanup_patches



  subroutine get_sources(npatch)
    implicit none

    integer npatch
    integer err

    ! Deallocate some of the source data

    if(allocated(source)) deallocate( source )


    ! Read in the grid

    call read_patch_grid( npatch, err )
    if( err .eq. 0 ) then
       write(*,*) ' Error reading patch # ', npatch,' exiting '
       stop
    end if

    ! Allocate the source terms
    ! Time domain data read in
          
    if( solid_surface ) then

       if(allocated(normal_x)) deallocate( normal_x )
       if(allocated(normal_y)) deallocate( normal_y )
       if(allocated(normal_z)) deallocate( normal_z )
       if(associated(thick)) deallocate( thick )

       allocate( normal_x(imax, jmax), normal_y(imax, jmax) )
       allocate( normal_z(imax, jmax) )

       allocate( source(nsamples, 2, imax, jmax) )
       allocate( thick(1, imax, jmax) )

       call time_domain_solid( npatch )
    else

       allocate( source(nsamples, 8, imax, jmax) )

       call time_domain_penetrable( npatch )
    end if

  end subroutine get_sources


  subroutine get_time_derivs(q, nvars, nsamples, imax, jmax, dt, npatch)
    implicit none

    integer, intent(IN) :: nsamples, imax, jmax, nvars, npatch
    FLOATS, intent(IN) :: dt
    FLOATS, dimension(nsamples, nvars, imax, jmax) :: q

    integer i, j, n, var, nv

    nv = nvars / 2

    ! Calculate the time derivatives of q(:,1:nv,:,:) and store in 
    ! q(:,nv+1:nvars,:,:)
    ! 4th order on the interior, and
    ! second order near boundaries

    do j = 1, jmax
       do i = 1, imax
          do var = 1, nv
             n = 1

             q(n,var+nv,i,j) = (-1.5d0 * q(n,var,i,j) + 2.d0 * q(n+1,var,i,j) &
                  - 0.5d0 * q(n+2,var,i,j)) / dt

             n = 2
             q(n,var+nv,i,j) = (q(n+1,var,i,j)  -  q(n-1,var,i,j))*0.5d0 / dt


             do n = 3, nsamples - 2

                q(n,var+nv,i,j) = (q(n-2,var,i,j)  - 8.d0 * q(n-1,var,i,j) & 
                     + 8.d0 * q(n+1,var,i,j)  -  q(n+2,var,i,j))/12.d0 / dt

             end do

             n = nsamples - 1
             q(n,var+nv,i,j) = (q(n+1,var,i,j)  -  q(n-1,var,i,j))*0.5d0 / dt

             n = nsamples

             q(n,var+nv,i,j) = (1.5d0 * q(n,var,i,j) - 2.d0 * q(n-1,var,i,j) &
                  + 0.5d0 * q(n-2,var,i,j)) / dt

          end do
       end do
    end do

  end subroutine get_time_derivs


  subroutine get_metrics(xyz, metrics, imax, jmax)
    integer imax, jmax
    FLOATS, dimension(imax, jmax, 3) :: xyz
    FLOATS, dimension(imax, jmax, 6), target :: metrics
    
    integer i, j
    FLOATS, dimension(:,:), pointer :: x_xi, y_xi, z_xi, x_eta, y_eta, z_eta

    x_xi  => metrics(:,:,1)
    x_eta => metrics(:,:,2)
    y_xi  => metrics(:,:,3)
    y_eta => metrics(:,:,4)
    z_xi  => metrics(:,:,5)
    z_eta => metrics(:,:,6)


    ! Calculate the xi (i) directed derivatives. 4th order on the interior, and
    ! second order near boundaries

    do j = 1, jmax
       i = 1

       x_xi(i,j) = (-1.5d0 * xyz(i, j, 1) + 2.d0 * xyz(i+1, j, 1) &
            - 0.5d0 * xyz(i+2, j, 1))
       y_xi(i,j) = (-1.5d0 * xyz(i, j, 2) + 2.d0 * xyz(i+1, j, 2) &
            - 0.5d0 * xyz(i+2, j, 2))
       z_xi(i,j) = (-1.5d0 * xyz(i, j, 3) + 2.d0 * xyz(i+1, j, 3) &
            - 0.5d0 * xyz(i+2, j, 3))

       i = 2
       x_xi(i,j) = (xyz(i+1, j, 1)  -  xyz(i-1, j, 1))*0.5d0
       y_xi(i,j) = (xyz(i+1, j, 2)  -  xyz(i-1, j, 2))*0.5d0
       z_xi(i,j) = (xyz(i+1, j, 3)  -  xyz(i-1, j, 3))*0.5d0


       do i = 3, imax-2
          
!!$          x_xi(i,j) = (xyz(i-2, j, 1)  - 8.d0 * xyz(i-1, j, 1) & 
!!$               + 8.d0 * xyz(i+1, j, 1)  -  xyz(i+2, j, 1))/12.d0
!!$
!!$          y_xi(i,j) = (xyz(i-2, j, 2)  - 8.d0 * xyz(i-1, j, 2) & 
!!$               + 8.d0 * xyz(i+1, j, 2)  -  xyz(i+2, j, 2))/12.d0
!!$
!!$          z_xi(i,j) = (xyz(i-2, j, 3)  - 8.d0 * xyz(i-1, j, 3) & 
!!$               + 8.d0 * xyz(i+1, j, 3)  -  xyz(i+2, j, 3))/12.d0


          x_xi(i,j) = 0.5d0 * (xyz(i+1, j, 1) -  xyz(i-1, j, 1))
          y_xi(i,j) = 0.5d0 * (xyz(i+1, j, 2) -  xyz(i-1, j, 2))
          z_xi(i,j) = 0.5d0 * (xyz(i+1, j, 3) -  xyz(i-1, j, 3))


       end do

       i = imax - 1
       x_xi(i,j) = (xyz(i+1, j, 1)  -  xyz(i-1, j, 1))*0.5d0
       y_xi(i,j) = (xyz(i+1, j, 2)  -  xyz(i-1, j, 2))*0.5d0
       z_xi(i,j) = (xyz(i+1, j, 3)  -  xyz(i-1, j, 3))*0.5d0

       i = imax

       x_xi(i,j) = (1.5d0 * xyz(i, j, 1) - 2.d0 * xyz(i-1, j, 1) &
            + 0.5d0 * xyz(i-2, j, 1))
       y_xi(i,j) = (1.5d0 * xyz(i, j, 2) - 2.d0 * xyz(i-1, j, 2) &
            + 0.5d0 * xyz(i-2, j, 2))
       z_xi(i,j) = (1.5d0 * xyz(i, j, 3) - 2.d0 * xyz(i-1, j, 3) &
            + 0.5d0 * xyz(i-2, j, 3))

    end do


    ! Calculate the eta (j) directed derivatives. 4th order on the interior,
    ! and second order near boundaries

    do i = 1, imax
       j = 1

       x_eta(i,j) = (-1.5d0 * xyz(i, j, 1) + 2.d0 * xyz(i, j+1, 1) &
            - 0.5d0 * xyz(i, j+2, 1))
       y_eta(i,j) = (-1.5d0 * xyz(i, j, 2) + 2.d0 * xyz(i, j+1, 2) &
            - 0.5d0 * xyz(i, j+2, 2))
       z_eta(i,j) = (-1.5d0 * xyz(i, j, 3) + 2.d0 * xyz(i, j+1, 3) &
            - 0.5d0 * xyz(i, j+2, 3))

       j = 2
       x_eta(i,j) = (xyz(i, j+1, 1)  -  xyz(i, j-1, 1))*0.5d0
       y_eta(i,j) = (xyz(i, j+1, 2)  -  xyz(i, j-1, 2))*0.5d0
       z_eta(i,j) = (xyz(i, j+1, 3)  -  xyz(i, j-1, 3))*0.5d0


       do j = 3, jmax-2
          
!!$          x_eta(i,j) = (xyz(i, j-2, 1)  - 8.d0 * xyz(i, j-1, 1) & 
!!$               + 8.d0 * xyz(i, j+1, 1)  -  xyz(i, j+2, 1))/12.d0
!!$
!!$          y_eta(i,j) = (xyz(i, j-2, 2)  - 8.d0 * xyz(i, j-1, 2) & 
!!$               + 8.d0 * xyz(i, j+1, 2)  -  xyz(i, j+2, 2))/12.d0
!!$
!!$          z_eta(i,j) = (xyz(i, j-2, 3)  - 8.d0 * xyz(i, j-1, 3) & 
!!$               + 8.d0 * xyz(i, j+1, 3)  -  xyz(i, j+2, 3))/12.d0

          x_eta(i,j) = 0.5d0 * (xyz(i, j+1, 1) -  xyz(i, j-1, 1))
          y_eta(i,j) = 0.5d0 * (xyz(i, j+1, 2) -  xyz(i, j-1, 2))
          z_eta(i,j) = 0.5d0 * (xyz(i, j+1, 3) -  xyz(i, j-1, 3))


       end do

       j = jmax - 1
       x_eta(i,j) = (xyz(i, j+1, 1)  -  xyz(i, j-1, 1))*0.5d0
       y_eta(i,j) = (xyz(i, j+1, 2)  -  xyz(i, j-1, 2))*0.5d0
       z_eta(i,j) = (xyz(i, j+1, 3)  -  xyz(i, j-1, 3))*0.5d0


       j = jmax

       x_eta(i,j) = (1.5d0 * xyz(i, j, 1) - 2.d0 * xyz(i, j-1, 1) &
            + 0.5d0 * xyz(i, j-2, 1))
       y_eta(i,j) = (1.5d0 * xyz(i, j, 2) - 2.d0 * xyz(i, j-1, 2) &
            + 0.5d0 * xyz(i, j-2, 2))
       z_eta(i,j) = (1.5d0 * xyz(i, j, 3) - 2.d0 * xyz(i, j-1, 3) &
            + 0.5d0 * xyz(i, j-2, 3))

    end do

  end subroutine get_metrics


end module patches



