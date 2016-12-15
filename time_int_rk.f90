MODULE rk_mod
  USE precision
  USE share_kry
  USE sizes
  USE elliptic_mod
  USE pde
  USE share_consts
  USE user_case
  USE parallel

  IMPLICIT NONE
CONTAINS

!--************************************************************************ 
!--Begin RK time step subroutines
!--************************************************************************
SUBROUTINE time_adv_rk2 (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  n = nttl
  ne = n_integrated
  ng = nttl/ne
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep',nttl )
  IF (ALLOCATED(u_for_BCs)) DEALLOCATE(u_for_BCs)
  ALLOCATE (u_for_BCs(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_for_BCs',nttl )

  u_prev_timestep = u

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u*
  u_for_BCs = curu
  CALL project_BC (curu, meth)

  currhs = RK_rhs (curu, p) !f*
  u      = u_prev_timestep + ddt*currhs !u_n+1  
  u_for_BCs = u
  CALL project_BC (u, meth)
  
  t_local = t_local + ddt
  CALL user_project (u, p, nwlt_in, meth)
END SUBROUTINE time_adv_rk2

SUBROUTINE time_adv_rk4 (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  n = nttl
  ne = n_integrated
  ng = nttl/ne
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep',nttl )
  IF (ALLOCATED(u_for_BCs)) DEALLOCATE(u_for_BCs)
  ALLOCATE (u_for_BCs(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_for_BCs',nttl )


  u_prev_timestep = u

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u*
  u_for_BCs = curu
  CALL project_BC (curu, meth)
  u      = currhs !f_n  

  currhs = RK_rhs (curu, p) !f*
  curu   = u_prev_timestep + ddt/2.0_pr*currhs !u**
  u_for_BCs = curu
  CALL project_BC (curu, meth)
  u      = u + 2*currhs !f_n + 2f*
 
  currhs = RK_rhs (curu, p) !f**
  curu   = u_prev_timestep + ddt*currhs !u***
  u_for_BCs = curu
  CALL project_BC (curu, meth)
  u      = u + 2*currhs !f_n + 2f* + 2f**

  currhs = RK_rhs (curu, p) !f***
  u      = u_prev_timestep + ddt/6.0_pr*(u + currhs) !u_n + dt/6*(f_n + 2f* + 2f** + f***)
  u_for_BCs = u
  CALL project_BC (u, meth)
  
  t_local = t_local + ddt
  CALL user_project (u, p, nwlt_in, meth)
END SUBROUTINE time_adv_rk4

SUBROUTINE time_adv_rk2tvd (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  n = nttl
  ne = n_integrated
  ng = nttl/ne
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep',nttl )
  IF (ALLOCATED(u_for_BCs)) DEALLOCATE(u_for_BCs)
  ALLOCATE (u_for_BCs(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_for_BCs',nttl )

 
  u_prev_timestep = u

  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt*currhs !u*
  u_for_BCs = curu
  CALL project_BC (curu, meth)

  currhs = RK_rhs (curu, p) !f*
  u      = (u_prev_timestep + curu + ddt*currhs)/2.0_pr  !(u_n + u* + dt.f*)/2
  u_for_BCs = u
  CALL project_BC (u, meth)
  
  t_local = t_local + ddt
  CALL user_project (u, p, nwlt_in, meth)
END SUBROUTINE time_adv_rk2tvd

SUBROUTINE time_adv_rk3tvd (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  n = nttl
  ne = n_integrated
  ng = nttl/ne
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep',nttl )
  IF (ALLOCATED(u_for_BCs)) DEALLOCATE(u_for_BCs)
  ALLOCATE (u_for_BCs(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_for_BCs',nttl )


  u_prev_timestep = u

  !! STEP 1
  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  curu   = u_prev_timestep + ddt*currhs !u*
  u_for_BCs = curu

  !CALL project_filter(curu,nwlt_in,4)

  CALL local_lowpass_filt_highorder(curu(:), j_lev, nwlt_in, n_integrated, 1, n_integrated, 4, 3) 

  CALL project_BC (curu, meth)

  !! STEP 2
  currhs = RK_rhs (curu, p) !f*
  curu   = (3.0_pr*u_prev_timestep + curu + ddt*currhs)/4.0_pr !u** = 3/4.u_n + 1/4.u* + dt/4.f*
  u_for_BCs = curu

  !CALL project_filter(curu,4)

  CALL local_lowpass_filt_highorder(curu(:), j_lev, nwlt_in, n_integrated, 1, n_integrated, 4, 3) 
  CALL project_BC (curu, meth)

  !! STEP 3
  currhs = RK_rhs (curu, p) !f**
  u      = (u_prev_timestep + 2.0_pr*(curu + ddt*currhs))/3.0_pr !1/3.u_n + 2/3.u** + 2/3.dt.f**
  u_for_BCs = u

  !CALL project_filter(u,nwlt_in,4)
  CALL local_lowpass_filt_highorder(u(:), j_lev, nwlt_in, n_integrated, 1, n_integrated, 4, 3) 

  CALL project_BC (u, meth)

  t_local = t_local + ddt
  !CALL user_project (u, p, nwlt_in, meth)

END SUBROUTINE time_adv_rk3tvd

SUBROUTINE time_adv_euler (u, p,  nwlt_in, ddt, t_local)
  USE debug_vars
  USE parallel
  IMPLICIT NONE
  
  INTEGER, INTENT (IN) :: nwlt_in
  REAL (pr) :: ddt, t_local
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: u  !1D flat version of integrated variables without BC
  REAL (pr), DIMENSION (nwlt_in), INTENT (INOUT) :: p   

  INTEGER :: j, j_p, m, nttl
  REAL (pr), DIMENSION (nwlt_in*n_integrated) :: currhs, curu
  INTEGER, PARAMETER :: meth = 1
  INTEGER :: alloc_stat

  told = t_local
  nttl = nwlt_in*n_integrated
  
  IF (ALLOCATED(u_prev_timestep)) DEALLOCATE(u_prev_timestep)
  ALLOCATE (u_prev_timestep(1:nttl),STAT=alloc_stat)
  CALL test_alloc( alloc_stat, 'u_prev_timestep in rk2_time_step',nttl )
  u_prev_timestep = u

  n = nttl
  ne = n_integrated
  ng = nttl/ne

  ! first order accurte in time Explicit Euler
  currhs = RK_rhs (u_prev_timestep,p)  !f_n
  u      = u_prev_timestep + ddt*currhs !u_n+1  
  
  t_local = t_local + dt

  !--Projection step
  CALL user_project (u, p, nwlt_in, meth)

  !setting right boundary conditions
  CALL project_BC (u, meth)

END SUBROUTINE time_adv_euler

FUNCTION RK_rhs (Uvec,scalar)
  IMPLICIT NONE
  REAL (pr), DIMENSION (n), INTENT(IN) :: Uvec 
  REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
  REAL (pr), DIMENSION (n) :: RK_rhs
  RK_rhs = user_rhs (Uvec,scalar)
END FUNCTION RK_rhs

SUBROUTINE project_BC (Uvec, meth)
  IMPLICIT NONE
  REAL (pr), DIMENSION (n), INTENT(INOUT) :: Uvec
  INTEGER, INTENT(IN) :: meth
  REAL (pr), DIMENSION (n) :: rhs, RK_diag
  INTEGER :: ie, shift

  rhs = 0.0_pr  
  CALL user_algebraic_BC_rhs (rhs, ne, ng, j_lev)
  RK_diag = 0.0_pr
  CALL user_algebraic_BC (RK_diag, Uvec, ng, ne, j_lev, meth)
  rhs = rhs - RK_diag !f-Lu

  DO ie = 1, ne
     shift = nwlt*(ie-1)
     RK_diag(shift+nwlt_intrnl+1:shift+nwlt) = 1.0_pr
  END DO
  CALL user_algebraic_BC_diag (RK_diag, nwlt, ne, j_lev, meth)
  DO ie = 1, ne
     shift = nwlt*(ie-1)
     Uvec(shift+nwlt_intrnl+1:shift+nwlt)  = Uvec(shift+nwlt_intrnl+1:shift+nwlt) + rhs(shift+nwlt_intrnl+1:shift+nwlt)/RK_diag(shift+nwlt_intrnl+1:shift+nwlt)  
     !u_new = u_old + (f-Lu)/diag ... assumes that diagonal term is correct and there is no coupling
  END DO
  
END SUBROUTINE project_BC


SUBROUTINE project_filter (Uvec,nwlt_in,filter_support)
  USE precision
  USE sizes
  USE wlt_trns_vars
  USE parallel
#ifdef MULTIPROC
  USE wlt_trns_mod
  USE db_tree
#endif
  IMPLICIT NONE
  !INTEGER, INTENT(IN) ::   neq  ! number of equations in u
  !INTEGER, INTENT(IN) ::  mn_var, mx_var   ! min and max of second index of u that we are doing the 1st derivatives for.
  
  REAL (pr), DIMENSION (nwlt_in*n_integrated), INTENT(INOUT) :: Uvec
  INTEGER, INTENT(IN) :: nwlt_in,filter_support ! support of low-pass filter -filter_support:filter_support on thelocal scale 

  REAL (pr), DIMENSION (nwlt_in,n_integrated):: u_local
  REAL (pr), DIMENSION (nwlt_in,n_integrated) :: fuh

  REAL (pr) :: wf_1d(-filter_support:filter_support)
  REAL (pr) :: wf((2*filter_support+1)**dim), wf_loc((2*filter_support+1)**dim), u_loc((2*filter_support+1)**dim,1:n_integrated)
  INTEGER :: n_lowpassfilt, lowpassfilt_shift 
  INTEGER :: i_p(0:dim), i_p_f(0:dim), i_l(dim), i_h(dim), ixyz(dim), ixyz1(3)
  INTEGER :: step, i, j, k, kk, idim,ie,shift                                                                    
  LOGICAL :: mask_loc((2*filter_support+1)**dim)
  INTEGER :: ONE, i1(1), j_df, wlt_type, face_type
  REAL(pr) :: umm(2),alphaf = 0.495_pr
  
  INTEGER*8 :: ii, i_p_xyz(0:dim)

#ifdef MULTIPROC
  REAL(pr) :: u_tmp(1:n_integrated)
  LOGICAL :: var_mask(n_integrated)
  
  CALL  write_DB (u_local, nwlt_in, 1, n_integrated, j_lev)
  var_mask = .TRUE.
  ! any of them could be used here
  CALL request_known_list (var_mask, n_integrated, list_sig, j_lev)

!!CALL make_list_and_request (var_mask, n_integrated, list_sig, j_lev)

#endif
  
  DO ie = 1, ne
     shift = nwlt_in*(ie-1)
     u_local(1:nwlt_in,ie) = Uvec(shift+1:shift+nwlt_in)
  END DO

  
  ONE = 1
  ixyz = 0
  ixyz1 = 0 ! to ensure that it works with i_c(:,:,:), which is always 3-D
  
  n_lowpassfilt = 2*filter_support+1
  lowpassfilt_shift = filter_support+1
  wf_1d = 0.0_pr
   
  DO ii = 0,filter_support
     IF (ii == 0) THEN
        wf_1d(ii) = (93.0_pr + 70.0_pr*alphaf)/128.0_pr !1.0_pr - 35.0_pr/128.0_pr
     ELSE IF (ii == 1) THEN
        wf_1d(ii)  = (7.0_pr + 18.0_pr*alphaf)/32.0_pr - alphaf  !7.0_pr/32.0_pr
        wf_1d(-ii) = wf_1d(ii)
     ELSE IF (ii == 2) THEN
        wf_1d(ii)  = (-7.0_pr + 14.0_pr*alphaf)/64.0_pr !-7.0_pr/64.0_pr
        wf_1d(-ii) = wf_1d(ii)
     ELSE IF (ii == 3) THEN
        wf_1d(ii)  = (1.0_pr - 2.0_pr*alphaf)/32.0_pr !1.0_pr/32.0_pr
        wf_1d(-ii) = wf_1d(ii)
     ELSE IF (ii == 4) THEN
        wf_1d(ii)  = (-1.0_pr + 2.0_pr*alphaf)/256.0_pr!-1.0_pr/256.0_pr
        wf_1d(-ii) = wf_1d(ii)
     END IF
  END DO
  
  !--------------- global use ----------------------------------------
  i_p(0) = 1
  i_p_f(0) = 1
  i_p_f(1:dim) = n_lowpassfilt
  DO ii =1, dim
     i_p_f(ii) = i_p_f(ii-1)*i_p_f(ii)
  END DO
  
  wf = 1.0_pr
  DO ii = 1,i_p_f(dim)
     ixyz(1:dim) = -filter_support + INT(MOD(ii-1,i_p_f(1:dim))/i_p_f(0:dim-1)) 
     DO idim = 1, dim
        wf(ii) = wf(ii)*wf_1d(ixyz(idim))
     END DO
  END DO
  
  !=============================== new way ==============================================
  i_p_xyz(0) = 1
  DO i=1,dim
     i_p_xyz(i) = i_p_xyz(i-1)*(1+nxyz(i))
  END DO
  
  !low-pass filtering at j_filt_local level all the points at level of resolution j_filt_local and below
  DO j_df = j_lev,  MIN(j_lev,j_full), -1 !@
     step = 2**(j_lev-j_df)
     DO j = 1, j_df
        DO wlt_type = MIN(j-1,1),2**dim-1
           DO face_type = 0, 3**dim - 1
              DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length  
                 i = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i
                 ii = indx_DB(j_df,wlt_type,face_type,j)%p(k)%ixyz
                 ixyz(1:dim) = INT(MOD(ii-1,i_p_xyz(1:dim))/i_p_xyz(0:dim-1))
                 i_l = ixyz(1:dim) - filter_support*step
                 i_h = ixyz(1:dim) + filter_support*step
                 i_l = (1-prd(1:dim)) * MAX(0,i_l) + prd(1:dim) * i_l
                 i_h = (1-prd(1:dim)) * MIN(nxyz(1:dim),i_h) + prd(1:dim) * i_h
                 i_l = ( i_l-ixyz(1:dim) ) / step
                 i_h = ( i_h-ixyz(1:dim) ) / step
                 
                 i_p(1:dim) = (i_h-i_l) + 1
                 DO ii =1, dim
                    i_p(ii) = i_p(ii-1)*i_p(ii)
                 END DO
                 DO ii = 1,i_p(dim)
                    ixyz1(1:dim) = i_l + INT(MOD(ii-1,i_p(1:dim))/i_p(0:dim-1)) 
                    kk = 1 + SUM( (filter_support+ixyz1(1:dim))*i_p_f(0:dim-1) ) !how to convert 3-D coordinate to 1-D!
                    ixyz1(1:dim) = ixyz(1:dim)+ step*ixyz1(1:dim)
                    ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim) + prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz(1:dim),nxyz(1:dim))
#ifdef MULTIPROC
                    ! u from other processors are in the database, local processor u - in u(nwlt)
                    CALL set_filter_window_values (1, n_integrated, ixyz1(1:dim), j_lev, mask_loc(ii), u_tmp(1:n_integrated) )
                    u_loc(ii,1:n_integrated) = u_tmp(1:n_integrated)
#else
                    CALL get_indices_by_coordinate (1, ixyz1(:), j_lev, i1(1), 0)
                    mask_loc(ii) = LOGICAL( i1(1) > 0 )
                    u_loc(ii,1:n_integrated)    = u_local(MAX(ONE,i1(1)), 1:n_integrated) ! if i1 = 0, assign u(1) value, but do not use it in sum
#endif                    
                    wf_loc(ii)   = wf(kk)
                 END DO
                 DO ii = 1, n_integrated
                    fuh(i,ii) = SUM( u_loc(1:i_p(dim),ii) * wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) )/&
                                SUM( wf_loc(1:i_p(dim)), DIM = 1, MASK = mask_loc(1:i_p(dim)) )
                 END DO
              END DO
           END DO
        END DO
     END DO
  END DO
  u_local(:,1:n_integrated) = fuh(:,1:n_integrated)
  
  ixyz = 0
  
  DO ie = 1, n_integrated
     shift = nwlt_in*(ie-1)
     Uvec(shift+1:shift+nwlt_in) = u_local(1:nwlt_in,ie)  
  END DO
  
END SUBROUTINE project_filter

!--********************************
!--End RK time step subroutines
!--********************************

END MODULE rk_mod
