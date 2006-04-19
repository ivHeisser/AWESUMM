!
! Subgrid scale models 
! Dan Goldstein 

MODULE sgs_models
  USE precision
  USE share_consts
  USE pde
  USE wlt_trns_util_mod
  USE wlt_trns_mod



CONTAINS

!
! calculate sgs model forcing term
! Called in Solenoid 
!
! 
!
FUNCTION  sgs_mdl_force ( u, nlocal, jlev, meth)
  USE precision
  USE pde
  IMPLICIT NONE

  INTEGER,                         INTENT (IN) :: nlocal, jlev, meth
  REAL (pr), DIMENSION (nlocal,dim), INTENT (IN) :: u
  REAL (pr), DIMENSION (nlocal,dim) :: sgs_mdl_force

  INTEGER                                      :: idim,i
  REAL (pr), DIMENSION (nlocal,3-MOD(dim,3))   :: w ! vorticity, if dim=2 then w(1), dim==3 then w(1:3)
  REAL (pr), DIMENSION (nlocal,dim)            :: du, d2u

  ! variables used only for conservative form
  REAL (pr), DIMENSION (:,:) ,ALLOCATABLE :: s_ij 
  REAL (pr), DIMENSION (:)   ,ALLOCATABLE :: nu_t !turbulent eddy viscosity 
  REAL (pr), DIMENSION (:)   ,ALLOCATABLE :: twoSijSij


  !
  ! 
  ! 
  IF( sgsmodel > 0  ) THEN 
     PRINT *,'SGS model = ', sgsmodel
     !--Conservative form 
     ALLOCATE(s_ij(1:nlocal,6))
     ALLOCATE(nu_t(1:nlocal))
     ALLOCATE(twoSijSij(1:nlocal))

     

     CALL Sij( u,nlocal, s_ij(:,1:6) )

     DO i=1,nlocal
        twoSijSij(i) =  2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) )
     END DO

     !find nu_t turbulent eddy viscosity
     SELECT CASE (sgsmodel)
        CASE(1) !constant coefficient smagorinski
           IF( sgsmodel_coef1 == 0.0_pr ) THEN
              PRINT *,' sgsmodel_coef1 == 0.0, setting nu_t = 0.0 '
              nu_t = 0.0_pr
           ELSE
              Cs = sgsmodel_coef1
              PRINT *, 'Setting Cs = ', sgsmodel_coef1
              ! 
              ! calculate nu_t
              !
              CALL calc_nu_t( nu_t, s_ij, nlocal, Cs )
           END IF
        CASE(2:3) !dynamic coefficient smagorinski
           CALL smag_dyn ( nu_t,  nlocal, u ) 
           
        CASE DEFAULT
           PRINT *, 'Error, Unknown model type in sgs_mdl_force(), sgsmodel = ', sgsmodel
           PRINT *, 'Exiting...'
           STOP
     END SELECT 

     PRINT *, 'sgs_mdl_force() MINMAXVAL (nu_t(:) ) ',  &
          MINVAL (nu_t(:) ), MAXVAL (nu_t(:) )

! this needs to be changed to use dA/volume because sum(dA) is the
!volume of the domain I am not changign it now to stay consistent
! with phd runs DG 
     total_resolved_diss = SUM( dA*nu * twoSijSij)
     total_sgs_diss = SUM(dA* nu_t * twoSijSij)

     !
     ! Here nu_t(:) = Cs eps^2 * |S| 
     !

     ! this factor 2.0_pr *nu_t is because below we want  nu_t*2*sij so I just
     ! multiply the factor once here
     nu_t(:) =  2.0_pr *  nu_t(:)




     !find d ( nu*Sij)/dx_j
     CALL c_diff_fast(nu_t(:)*s_ij(:,1), du, d2u, jlev, nlocal, meth, 10) !d s_11/dx_i
     sgs_mdl_force(:,1) = du(:,1)!d s_11/dx_1
     CALL c_diff_fast(nu_t(:)*s_ij(:,2), du, d2u, jlev, nlocal, meth, 10) !d s_22/dx_i
     sgs_mdl_force(:,2) = du(:,2)!d s_22/dx_2
     CALL c_diff_fast(nu_t(:)*s_ij(:,3), du, d2u, jlev, nlocal, meth, 10) !d s_33/dx_i
     sgs_mdl_force(:,3) = du(:,3)!d s_33/dx_3
     CALL c_diff_fast(nu_t(:)*s_ij(:,4), du, d2u, jlev, nlocal, meth, 10) !d s_12/dx_i
     sgs_mdl_force(:,1) =  sgs_mdl_force(:,1) + du(:,2) ! d s_11/dx_1 + d s_12/dx_2
     sgs_mdl_force(:,2) =  sgs_mdl_force(:,2) + du(:,1) ! d s_22/dx_2 + d s_21/dx_1
     CALL c_diff_fast(nu_t(:)*s_ij(:,5), du, d2u, jlev, nlocal, meth, 10) !d s_13/dx_i
     sgs_mdl_force(:,1) =  sgs_mdl_force(:,1) + du(:,3) ! d s_11/dx_1 + d s_12/dx_2 + d s_13/dx_3
     sgs_mdl_force(:,3) =  sgs_mdl_force(:,3) + du(:,1) ! d s_33/dx_3 + d s_31/dx_1
     CALL c_diff_fast(nu_t(:)*s_ij(:,6), du, d2u, jlev, nlocal, meth, 10) !d s_23/dx_i
     sgs_mdl_force(:,2) =  sgs_mdl_force(:,2) + du(:,3) ! d s_22/dx_2 + d s_21/dx_1 + d s_23/dx_3
     sgs_mdl_force(:,3) =  sgs_mdl_force(:,3) + du(:,2) ! d s_33/dx_3 + d s_31/dx_1 + d s_32/dx_2


     DEALLOCATE(s_ij)
     DEALLOCATE(nu_t)
     DEALLOCATE(twoSijSij)

print *,'MinMaxVal sgs_mdl_force(:,1) ',  MINVAL(sgs_mdl_force(:,1)),&
     MAXVAL(sgs_mdl_force(:,1))
print *,'MinMaxVal sgs_mdl_force(:,2) ',  MINVAL(sgs_mdl_force(:,2)), &
     MAXVAL(sgs_mdl_force(:,2))
print *,'MinMaxVal sgs_mdl_force(:,3) ',  MINVAL(sgs_mdl_force(:,3)), &
     MAXVAL(sgs_mdl_force(:,3))
  ELSE
     sgs_mdl_force = 0.0_pr
  END IF



END  FUNCTION sgs_mdl_force

!
! this is a routine that was just used for finding 2 nu sum(sijsij)
! in the case of a non-adaptive grid. it was used only for testing so far.
! It needs to do a weighted sum to work with the adapted grid
!
! vis - viscosity 
SUBROUTINE find_2nu_sijsij( u, nwlt, viscosity) 
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (1:nwlt,1:dim) , INTENT (INOUT) :: u
  REAL (pr), DIMENSION (1:nwlt,6) :: s 
  REAL (pr)   viscosity,  smagcoef
  REAL (pr), DIMENSION (1:nwlt) :: SijSij
  INTEGER :: i

  smagcoef = 1.0

  CALL Sij( u,nwlt, s )

  SijSij = 0.0_pr
  DO i=1,nwlt
     SijSij(i) = SijSij(i) + s(i,1)*s(i,1) + s(i,2)*s(i,2) + s(i,3)*s(i,3) + &
               2.0_pr *( s(i,4)*s(i,4) + s(i,5)*s(i,5) + s(i,6)*s(i,6) )
  END DO


  PRINT *, 'sum 2 nu SijSij = ', 2.0_pr * viscosity * sum(SijSij)
  
!!$  DO i=1,6
!!$     s(
!!$  ENDDO
END SUBROUTINE find_2nu_sijsij

!
! find turbulent eddy viscosity for constant smagorinski coeffient model
!
! for now uses the model coeffient read from the input file: sgsmodel_coef1
!
! NOTE this should be done with Sij grid filt if DynSmodGridFilt==TRUE
! to make it consistent with the Dyn Mdl
!
SUBROUTINE calc_nu_t( nu_t, s_ij, nwlt, smagcoef ) 
   USE pde
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (1:nwlt) , INTENT (OUT) :: nu_t
  REAL (pr), DIMENSION (1:nwlt,6), INTENT (IN) :: s_ij 
  REAL (pr)  smagcoef
  REAL (pr), DIMENSION (1:nwlt) :: Smod
  INTEGER :: i

PRINT *, 'Calculating nu_t,  smagcoef = ', smagcoef
  !  Cs * ||S||, Cs = (C delta)^2
  DO i=1,nwlt
     nu_t(i) =  smagcoef * SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
  END DO

PRINT *, 'calc_nu_t() MIN/MAXVAL( nu_t ) = ', MINVAL(nu_t), MAXVAL(nu_t)

END SUBROUTINE calc_nu_t

!!
! find turbulent eddy viscosity for dynamic smagorinski  model
!
! dynCs -result 
! s_ij  - sij based on u>eps+adj
! nwlt
! u_in - u on current adaptive grid (u>eps+adj)
!
! Globals accessed
!  sgsmodel ! 2 averaged Dynamic coeff, 3 non-averaged,else error
!  Cs - Cs = the Averaged Dynamic Coeff (For either sgsmodel case)
!  sgsmodel_coef1 - Cs is multiplied by sgsmodel_coef1 (if sgsmodel_coef1 /= 0.0)
!
SUBROUTINE smag_dyn( nu_t,  nwlt, u_in ) 
   USE pde
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (1:nwlt), INTENT (INOUT) :: nu_t ! dynamic smagorinski coeffient
  REAL (pr), DIMENSION (1:nwlt,6) :: s_ij 
  REAL (pr), DIMENSION (1:nwlt,dim), INTENT (IN) :: u_in
  !REAL (pr)  smagcoef
  REAL (pr), DIMENSION (1:nwlt) :: Smod, Smod2, trace
  REAL (pr), DIMENSION (1:nwlt,6) :: SSijgeps,SM, L 
  INTEGER :: i

  IF( dim /= 3 ) THEN
     PRINT *, 'Error, Dynamic smagorinski model is only defined for 3D simulations'
     PRINT *, 'Exiting...'
     stop
  END IF

!TEST
! make test filter u_g_mdl_testfilt_mask == u_g_mdl_gridfilt_mask 
! make grid filter u_g_mdl_gridfilt_mask = 1.0 (none or eps +adj+recontruction chck)
! 
!u_g_mdl_testfilt_mask = u_g_mdl_gridfilt_mask
!u_g_mdl_gridfilt_mask = 1.0_pr
!
!

  !
  ! grid filter u_in, Save it in L(:,4:6)
  !
  L(:,4:6) = u_in(:,1:3)  
  CALL wlt_filt_wmask( L(:,4:6),3,u_g_mdl_gridfilt_mask)

  ! find Sij (based on grid filtered u)
  CALL Sij( L(:,4:6),nwlt, s_ij )

  ! find  ||S_gridfilt||
  DO i=1,nwlt
     Smod(i) =  SQRT( &
               2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
               4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
  END DO

  ! find ||S_gridfilt|| Sij_gridfilt (6 components)
  DO i=1,6
     SSijgeps(:,i) =  Smod(:) * s_ij(:,i)
  END DO

  !
  ! test filter ||S_gridfilt|| Sij_gridfilt 
  !
  CALL wlt_filt_wmask(SSijgeps,6,u_g_mdl_testfilt_mask)

  ! now SSijgeps == ( ||S_gridfilt|| Sij_gridfilt )_testfilt

  ! 
  !  test filter u and save in L(:,1:3)
  ! 
  L(:,1:3) = u_in(:,1:3)
  CALL wlt_filt_wmask(L(:,1:3) ,3,u_g_mdl_testfilt_mask) 

  ! find Sij based on the test filtered  u
  CALL Sij( L(:,1:3) ,nwlt, s_ij )
  
  ! find  ||S>2eps|| (store it in L(:,4) )
  DO i=1,nwlt
     Smod2(i) =  SQRT( &
        2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
        4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
  END DO


 
  ! find ||S>2eps|| Sij>2eps (6 components)
  DO i=1,6
     SM(:,i) = Smod2(:) * s_ij(:,i)
  END DO

  !now SM == ||S>2eps|| Sij>2eps

  !
  ! find Mij
  DO i=1,6
!!$     ! special case of either >eps or none grid filter with
!!$     ! >2eps test filter.  
!!$     IF( (mdl_filt_type_grid == 0 .OR. mdl_filt_type_grid == 1 ) &
!!$          .AND. mdl_filt_type_test == 2 ) THEN
        PRINT *,' Mij =',Mcoeff ,'* |S>2eps| Sij>2eps - (|S|Sij )>2eps '
        SM(:,i) = Mcoeff* SM(:,i) - SSijgeps(:,i)
!!$     ELSE
!!$        ! for other cases there may 
!!$        PRINT *,' Mij =  |S>test| Sij>test - (|S|Sij )>test '
!!$        SM(:,i) = SM(:,i) - SSijgeps(:,i)
!!$     END IF
  END DO

  !
  ! Subtract trace for Mij (in SM)
  ! only makes sense in dim=3 case
  !
  trace(:) = (SM(:,1) + SM(:,2) + SM(:,3)) 
  PRINT *,'Mij(), MINMAXVAL(trace(Mij)) =', MINVAL(trace),MAXVAL(trace)
  IF( Mijtraceless ) THEN
     DO i=1,nwlt
        trace(i) =  trace(i)/3.0_pr
        SM(i,1:3) = SM(i,1:3) - trace(i)
     END DO
     trace(:) = (SM(:,1) + SM(:,2) + SM(:,3)) 
     PRINT *,'Mij()_traceless, MINMAXVAL(trace(Mij)) =', MINVAL(trace),MAXVAL(trace)
  END IF


  !
  ! Now find L
  !

  !CALL wlt_filt_wmask(SSijgeps(:,1:3) ,3,u_g_mdl_gridfilt_mask) !filt u >eps
  
  !
  ! find u_gridfilt u_gridfilt
  !note   L(:,4:6) = u_in(:,1:3)_gridfilt
  SSijgeps(:,1) = L(:,4) * L(:,4) !u_in(:,1) * u_in(:,1)
  SSijgeps(:,2) = L(:,5) * L(:,5) !u_in(:,2) * u_in(:,2)
  SSijgeps(:,3) = L(:,6) * L(:,6) !u_in(:,3) * u_in(:,3)
  SSijgeps(:,4) = L(:,4) * L(:,5) !u_in(:,1) * u_in(:,2)
  SSijgeps(:,5) = L(:,4) * L(:,6) !u_in(:,1) * u_in(:,3)
  SSijgeps(:,6) = L(:,5) * L(:,6) !u_in(:,2) * u_in(:,3)

  !
  ! The first version is Lij = (ugrid ugrid)_test - u_test u_test
  !
  IF( .NOT. DynMdlFiltLijLast ) THEN
     CALL wlt_filt_wmask(SSijgeps(:,1:6) ,6,u_g_mdl_testfilt_mask) !testfilt Lij 
  END IF

  !
  ! find Lij, Note that u_test is in L(:,1:3)
  ! so the order is important here.
  !
  L(:,4) = SSijgeps(:,4) - L(:,1) * L(:,2)
  L(:,5) = SSijgeps(:,5) - L(:,1) * L(:,3)
  L(:,6) = SSijgeps(:,6) - L(:,2) * L(:,3)
  L(:,1) = SSijgeps(:,1) - L(:,1) * L(:,1)
  L(:,2) = SSijgeps(:,2) - L(:,2) * L(:,2)
  L(:,3) = SSijgeps(:,3) - L(:,3) * L(:,3)

  !
  ! The second  version is Lij = (ugrid ugrid - u_test u_test )_test
  !
  IF(  DynMdlFiltLijLast ) THEN
     CALL wlt_filt_wmask(L(:,1:6) ,6,u_g_mdl_testfilt_mask) !testfilt Lij 
  END IF

  !
  ! Subtract trace for Lij (in SM)
  ! only makes sense in dim=3 case
  !
  trace(:) = (L(:,1) + L(:,2) + L(:,3)) 
  PRINT *,'Lij(), MINMAXVAL(trace(Lij)) =', MINVAL(trace),MAXVAL(trace)
  IF( Lijtraceless ) THEN
     DO i=1,nwlt
        trace(i) =  trace(i)/3.0_pr
        L(i,1:3) = L(i,1:3) - trace(i)
     END DO
     trace(:) = (L(:,1) + L(:,2) + L(:,3)) 
     PRINT *,'Lij()_traceless, MINMAXVAL(trace(Lij)) =', MINVAL(trace),MAXVAL(trace)
  END IF


  !
  ! find find LijMij and MijMij
  ! (store LijMij in SSijgeps(:,1) and
  ! store MijMij in SSijgeps(:,2)
  !
  SSijgeps(:,1) = L(:,1)*SM(:,1) + L(:,2)*SM(:,2) + L(:,3)*SM(:,3) + &
                  2.0_pr *( L(:,4)*SM(:,4) + L(:,5)*SM(:,5) + L(:,6)*SM(:,6))
  SSijgeps(:,2) = SM(:,1)*SM(:,1) + SM(:,2)*SM(:,2) + SM(:,3)*SM(:,3) + &
                  2.0_pr *( SM(:,4)*SM(:,4) + SM(:,5)*SM(:,5) + SM(:,6)*SM(:,6))
 
 

  !
  ! find dynCs = <LijMij>/( MijMij) 
  ! 
  ! in either case calculate the averaged value of Cs
  ! to be logged in __.case_isoturb.log
  Cs = - 0.5* SUM(dA*SSijgeps(:,1)) / SUM(dA*SSijgeps(:,2))
  IF( sgsmodel_coef1 /= 0.0_pr ) THEN
     Cs =  Cs * sgsmodel_coef1
     PRINT *, 'smag_dyn() Setting  Cs =  Cs * sgsmodel_coef1 '
  END IF

  IF( clip_Cs ) THEN
     Cs =  MAX(Cs , 0.0_pr )
     PRINT *, 'Cs =  MAX(Cs , 0.0_pr ) '
  END IF
     
  IF( sgsmodel == 3 ) THEN !find local Cs
     nu_t(:) = - 0.5 *SSijgeps(:,1)/ SSijgeps(:,2)
     IF( sgsmodel_coef1 /= 0.0_pr ) THEN
        nu_t(:) =   nu_t(:) * sgsmodel_coef1
        PRINT *, 'smag_dyn() Setting  Clocal(:) =  Clocal(:) * sgsmodel_coef1 '
     END IF
     IF( clip_Cs ) THEN
        PRINT *, ' Number of points in Clocal to be clipped:',COUNT( nu_t(:) < 0.0_pr )
         nu_t(:) =  MAX( nu_t(:) , 0.0_pr )
        PRINT *, 'Cs_local =  MAX(Cs_local , 0.0_pr ) '
     END IF

  ENDIF  
  
  PRINT *,'Dynamic Smagorinski Coeff = ', Cs

  !
  ! here we need |S_(on adaptive grid)|
  ! in other word we need |S| with Sij based on u_in
  ! IF( mdl_filt_type_grid == 0 ) then Smod has what we need from
  ! above. If not we need to recalculate it.
  IF( mdl_filt_type_grid /= 0 .AND. .NOT. DynSmodGridFilt ) THEN
     PRINT *,'smag_dyn() Recalculate Smod for eps+adj grid'
     ! find Sij based on u_in
     CALL Sij( u_in(:,1:3),nwlt, s_ij )

     ! find  ||S_gridfilt||
     DO i=1,nwlt
        Smod(i) =  SQRT( &
             2.0_pr *(  s_ij(i,1)*s_ij(i,1) + s_ij(i,2)*s_ij(i,2) + s_ij(i,3)*s_ij(i,3) ) + &
             4.0_pr *( s_ij(i,4)*s_ij(i,4) + s_ij(i,5)*s_ij(i,5) + s_ij(i,6)*s_ij(i,6) ) )
     END DO

  END IF
  
  ! Now calculate nu_t
  !  Cs * ||S||
  IF( sgsmodel == 2 ) nu_t(:) =  Cs * Smod(:)
  ! non-averaged Cs case
  IF( sgsmodel == 3 ) nu_t(:) =  nu_t(:) * Smod(:)



    
  !
  ! clip nu + nu_t(:) if called for
  !
  IF( clip_nu_nut ) THEN
     PRINT *, 'Dyn_Smag number of points of (nu +  nu_t(:)) < 0.0 =',&
          COUNT( nu + nu_t(:) < 0.0_pr )
           nu_t(:) =  MAX( nu_t(:), -nu )
     PRINT *, 'vis() After clipping MINMAXVAL ((nu + nu_t(:)) ) ',&
          MINVAL (nu + nu_t(:) ), MAXVAL (nu + nu_t(:) )
  END IF




PRINT *,'smag_dyn(), MINMAXVAL(nu_t(:)) =',  MINVAL(nu_t(:)), MAXVAL(nu_t(:))


END SUBROUTINE smag_dyn

!
! Calculate 6 unique components of Sij
!
! return result in s
! s(:,1) = s_11
! s(:,2) = s_22
! s(:,3) = s_33
! s(:,4) = s_12
! s(:,5) = s_13
! s(:,6) = s_23
!
SUBROUTINE Sij( u,nwlt, s ) 
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: nwlt
  REAL (pr), DIMENSION (1:nwlt,1:dim) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:nwlt,6) , INTENT (OUT):: s

  REAL (pr), DIMENSION (1:nwlt,dim) ::du, d2u
  REAL (pr), DIMENSION (1:nwlt) :: trace

  INTEGER, PARAMETER :: meth=1 ! used meth=1 to match calc_vort()
  INTEGER :: i


  ! du/dxi
  CALL c_diff_fast (u(:,1), du, d2u, j_lev, nwlt ,meth, 10)
  
  s(:,1) = du(:,1) ! s_11
  s(:,4) = du(:,2) ! s_12
  IF(dim==3) s(:,5) = du(:,3) ! s_13

  ! dv/dxi
  CALL c_diff_fast (u(:,2), du, d2u, j_lev, nwlt ,meth, 10)
  
  s(:,2) = du(:,2) ! s_22
  s(:,4) = 0.5_pr * ( s(:,4) + du(:,1) ) ! 0.5* (s_12 + s_21)
  IF(dim==3) s(:,6) = du(:,3) ! s_23
 
  ! dw/dxi
  IF(dim==3) THEN
     CALL c_diff_fast (u(:,3), du, d2u, j_lev, nwlt ,meth, 10)
  
     s(:,3) = du(:,3) ! s_33
     s(:,5) = 0.5_pr * ( s(:,5) + du(:,1) ) ! 0.5* (s_13 + s_31)
     s(:,6) = 0.5_pr * ( s(:,6) + du(:,2) ) ! 0.5* (s_23 + s_32)
  END IF


  !
  ! Subtract trace 
  ! only makes sense in dim=3 case
  !
  DO i=1,nwlt
     trace(i) = (s(i,1) + s(i,2) + s(i,3)) /3.0_pr
     s(i,1:3) = s(i,1:3) - trace(i)
  END DO
  PRINT *,'sij(), MINMAXVAL(trace(sij)) =', MINVAL(trace),MAXVAL(trace)
  !
  ! filter the components of Sij at >eps
  ! (We won't do this for now)
  !!CALL wlt_filt_wmask(s,6,u_g_mdl_gridfilt_mask)

 
END SUBROUTINE Sij

!
! wlt filter u with the mask
! u is passed in real space
!
SUBROUTINE wlt_filt_wmask(u,ie,mask)
  USE pde
  USE sizes
  IMPLICIT NONE
  INTEGER,    INTENT (IN) :: ie
  REAL (pr), DIMENSION (1:nwlt,1:ie) , INTENT (INOUT) :: u
  REAL (PR), DIMENSION (1:nwlt)      ,INTENT (IN) :: mask

  INTEGER i


PRINT *,'wlt_filt_wmask(), nwlt = ',  nwlt
PRINT *,'wlt_filt_wmask(), ie = ',  ie
PRINT *,'wlt_filt_wmask(), sum(mask) = ',  sum(mask)

  CALL c_wlt_trns (u, ie, 1, ie, HIGH_ORDER, WLT_TRNS_FWD)

  DO i = 1, ie
     u(:,i) = u(:,i)*mask
  END DO
     
  CALL c_wlt_trns (u,  ie, 1, ie, HIGH_ORDER, WLT_TRNS_INV)

END SUBROUTINE wlt_filt_wmask


!
! setup the model filter masks. (only called if we are using a sgs model)
! u - filed components in wlt space
! nwlt number of active wlts
!
! u
! scl
! type_grid   - type of grid filter
! type_test   _ type of test filter
!   - defined types: 
!         MDL_FILT_NONE - 0: no filter (mask all 1.0_pr)
!         MDL_FILT_EPS  - 1:  u > eps filter
!         MDL_FILT_2EPS - 2:  u > 2eps filter
!         MDL_FILT_jm1  - 3:  retain all collocation pts up to level j-1 (LES)
!
! 
SUBROUTINE  make_mdl_filts( u , scl , type_grid, type_test) 
  USE precision
  USE pde
  USE sizes
  IMPLICIT NONE
  REAL (pr), DIMENSION (1:nwlt,1:dim) , INTENT (IN) :: u
  REAL (pr), DIMENSION (1:n_var), INTENT (IN) :: scl
  INTEGER  , INTENT(IN) :: type_grid, type_test

  INTEGER ie,i
  REAL (pr), DIMENSION (1:nwlt,1)  :: utmp
  INTEGER ,SAVE :: nwlt_saved = -1 ! set to -1 so masks get allocated on first call

PRINT *,' top make_mdl_filts nwlt =' , nwlt

  !
  ! Allocate masks if necessary
  !
  IF( nwlt /= nwlt_saved ) THEN
     IF( ALLOCATED(u_g_mdl_gridfilt_mask)) DEALLOCATE(u_g_mdl_gridfilt_mask)
     IF( ALLOCATED(u_g_mdl_testfilt_mask)) DEALLOCATE(u_g_mdl_testfilt_mask)
     ALLOCATE(u_g_mdl_gridfilt_mask(1:nwlt))
     ALLOCATE(u_g_mdl_testfilt_mask(1:nwlt))
     nwlt_saved = nwlt
  END IF


u_g_mdl_gridfilt_mask = 0.0_pr
u_g_mdl_testfilt_mask = 0.0_pr

!
! NOTE this should be changed so one call to c_wlt_trns does 1:dim transform. Much faster
!

PRINT *,'make_mdl_filts 2'
  DO ie = 1, dim
PRINT *,'make_mdl_filts 3'
     utmp(:,1) = u(:,ie) !save a tmp copy of u
PRINT *,'make_mdl_filts 4'
     CALL c_wlt_trns (utmp(1:nwlt,1), 1, 1, 1, HIGH_ORDER, WLT_TRNS_FWD)

 PRINT *,'make_mdl_filts 5'
    ! grid filter
      
      CALL mdl_filt( u_g_mdl_gridfilt_mask, utmp(1:nwlt,1) , scl(ie) , type_grid )

PRINT *,'make_mdl_filts 6'
      ! test filter
       
      CALL mdl_filt( u_g_mdl_testfilt_mask, utmp(1:nwlt,1) , scl(ie) , type_test )

  END DO
PRINT *,'make_mdl_filts 7'
 
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_gridfilt_mask) = ', SUM(u_g_mdl_gridfilt_mask(1:nwlt))
PRINT *, 'in make_mdl_filts, SUM(u_g_mdl_testfilt_mask) = ', SUM(u_g_mdl_testfilt_mask(1:nwlt))
PRINT *, 'nwlt, nwlt_saved',nwlt, nwlt_saved

END SUBROUTINE  

!
! set the mdl filt mask
! u - in wlt space
! scl
! type - type of filter
!
SUBROUTINE mdl_filt( filt_mask, u , scl , type) 
  USE precision
  USE pde
  USE sizes
  IMPLICIT NONE
  REAL (pr), DIMENSION (1:nwlt,1) , INTENT (IN) :: u
  REAL (pr), INTENT (IN) :: scl
  REAL (pr), DIMENSION (1:nwlt) , INTENT (INOUT) :: filt_mask
  INTEGER  , INTENT(IN) :: type

  REAL (pr) m
  INTEGER ie,i, j_out 



  ! no filter
  IF( type == 0 ) THEN
     filt_mask(:) = 1.0_pr 
  ! eps or 2eps filter
  ELSE IF( type == 1 .or. type == 2 ) THEN
     IF( type == 1 ) THEN 
        m = eps*scl
        PRINT *,'m = eps*scl = ', m
     ELSE IF( type == 2 )  THEN 
        m = 2.0_pr * eps*scl
        PRINT *,'m = 2.0_pr * eps*scl = ', m
     END IF
     DO i= 1,nwlt
        ! I am not sure why I had this in IF:   .AND. filt_mask(i) /= 1.0_pr 
        IF(u(i,1) >= m ) filt_mask(i) = 1.0_pr
     END DO
  ELSE IF( type == 3 ) THEN
  ! LES level filter at j-1
     DO i= 1,nwlt
        j_out = MAX (ij2j(indx(i,1),j_lev), ij2j(indx(i,2),j_lev))
        IF( dim == 3 ) j_out = MAX (j_out, ij2j(indx(i,3),j_lev) )
        IF( j_out <= j_lev -1 ) filt_mask(i) = 1.0_pr
 
!WRITE(*,'("XLES levfilt i=",I5," J_lev=",I1," J_out=",I5," ij2j = ",I1,",",I1,",",I1,"filt_mask(i) = ",f12.5)')  i, j_lev,j_out, ij2j(indx(i,1),j_lev), ij2j(indx(i,2),j_lev),ij2j(indx(i,3),j_lev), filt_mask(i)
     END DO
  ELSE IF( type == 4 ) THEN
  ! LES level filter at j-2
     DO i= 1,nwlt
        j_out = MAX (ij2j(indx(i,1),j_lev), ij2j(indx(i,2),j_lev))
        IF( dim == 3 ) j_out = MAX (j_out, ij2j(indx(i,3),j_lev) )
        IF( j_out <= j_lev -2 ) filt_mask(i) = 1.0_pr
      END DO
  ELSE
  ! ERROR
     PRINT *,' Error in mdl_filt(), unknown filt type :', type
     PRINT *,' Exiting....'
     stop
   END IF
 
END SUBROUTINE mdl_filt

END MODULE
