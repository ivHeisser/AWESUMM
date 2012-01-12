subroutine divide(nobservers, obs_start, obs_end, &
     npatches, patch_list, patch_end, npatches_used, usable_patches)
  use read_patches
  use mympi

  implicit none

  integer nobservers, obs_start, obs_end
  integer, dimension(npatches) :: patch_list
  integer npatches, patch_end
  integer n, i, j, pts_per_proc, index
  integer, dimension(npatches) :: patch_pts, patch_index
  integer, dimension(num_tasks) :: proc_pts
  integer npatches_used
  integer, dimension(npatches_used) :: usable_patches
  

  obs_start = 1
  obs_end = nobservers

  if( npatches_used == 0 ) then

     do n = 1, npatches
        patch_list(n) = n
        patch_index(n) = n
        patch_pts(n) = idim(n) * jdim(n) * kdim(n)
     end do
     patch_end = npatches

  else

     do n = 1, npatches_used
        patch_list(n) = usable_patches(n)
        patch_index(n) = n
        patch_pts(n) = idim(n) * jdim(n) * kdim(n)
     end do
     patch_end = npatches_used
     npatches = npatches_used

  end if
     

  if( num_tasks <= 1 ) then
     return
  end if

  ! If the number of processors goes evenly into the number of patches
  ! then go that route

  if( mod(npatches, num_tasks) == 0 .or. npatches/num_tasks > 2 .or. &
       (nobservers < num_tasks .and. npatches >= num_tasks) ) then

     ! Sort the list of the number of points in each patch

      do i = 1, npatches-1
        do j = i+1, npatches
          if( patch_pts(i) < patch_pts(j) ) then
            index          = patch_index(i)
            patch_index(i) = patch_index(j)
            patch_index(j) = index
            index          = patch_pts(i)
            patch_pts(i)   = patch_pts(j)
            patch_pts(j)   = index
          endif
        enddo
      enddo    

      proc_pts = 0

      ! Start assigning patches based on the number of pts. Assign the first 
      ! num_tasks blocks to each of the nodes.

      proc_pts(1:num_tasks) = patch_pts(num_tasks:1:-1)
      
      ! RECORD which patch is assigned to me
      patch_end = 1
      patch_list(patch_end) = patch_index(num_tasks - myid)

      ! Loop over the rest of the patches assigning them to the proc with the
      ! fewest points

      do n = num_tasks+1, npatches

         index = minloc(proc_pts, 1)
         proc_pts(index) = proc_pts(index) + patch_pts(n)
         if( index == myid+1 ) then
            patch_end = patch_end + 1
            patch_list(patch_end) = patch_index(n)
         end if
      end do

      if( myid == 0 ) then
         write(*,*) 'Breaking by pts ', myid, patch_end, proc_pts(myid+1)
      end if

  else

     n = nobservers / num_tasks

     obs_start = 1 + myid * n
     obs_end = (myid+1) * n

     if( myid == num_tasks - 1 ) then
        obs_end = nobservers
     end if

  end if

end subroutine divide




