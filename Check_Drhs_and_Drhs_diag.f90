MODULE check_Drhs_and_Drhs_diag
  USE sizes
  USE wlt_vars
  USE share_kry
  USE precision
  USE parallel
  USE error_handling
  USE input_file_reader
  USE print_array

  LOGICAL,   PROTECTED :: debug_Drhs = .FALSE., debug_Drhs_diag = .FALSE.
  INTEGER,   PROTECTED :: Number_of_rand_points = 100
  REAL (pr), PROTECTED :: delta_thr = 1.0E-10_pr, delta_rel = 1.0E-3_pr, tol_check_Drhs = 1.0E-4_pr, delta_step = 1.0E-4_pr

  PUBLIC :: &
    debug_Drhs_read_input, &
    user_Drhs_debug,       &
    user_Drhs_diag_debug
CONTAINS
  SUBROUTINE debug_Drhs_read_input()
    IMPLICIT NONE

    IF (par_rank.EQ.0) THEN
       PRINT *, '*******************Debugging DRHS and Drhs_diag Inputs*******************'
    END IF

    CALL input_logical ('debug_Drhs',debug_Drhs,'default', 'debug_Drhs: T Drhs debug, No Drhs debugging')
    CALL input_logical ('debug_Drhs_diag',debug_Drhs_diag,'default', 'debug_Drhs_diag: T Drhs_diag debug, No Drhs_diag debugging')
    CALL input_integer ('Number_of_rand_points',Number_of_rand_points,'default', 'Number_of_rand_points: Number of random points for Drhs_diag_debug')
    CALL input_real ('delta_tr',delta_thr,'default', 'delta_thr: threshold of zero value')
    CALL input_real ('delta_rel',delta_rel,'default', 'delta_rel: relative disturbance')
    CALL input_real ('delta_step',delta_step,'default', 'delta_step: step of an increment')
    CALL input_real ('tol_check_Drhs',tol_check_Drhs,'default', 'tol_check_Drhs: tolerance of derivative residual')

  END SUBROUTINE debug_Drhs_read_input

  SUBROUTINE user_Drhs_debug(Fun, press_prev, int_Drhs_debug, int_Drhs, u_p, u_prev, meth, nlocal, ne_local )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth, nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(IN) :: int_Drhs
    REAL (pr), DIMENSION (nlocal),          INTENT(IN) :: press_prev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(OUT):: int_Drhs_debug
    REAL (pr), DIMENSION (nlocal*ne_local)             :: diff_Drhs
    REAL (pr), DIMENSION (nlocal,ne_local)             :: s
    ! REAL (pr), DIMENSION (nlocal*ne_local)             :: int_Drhs_by_du_debug2, !int_Drhs_by_du
    REAL (pr), DIMENSION (       ne_local)             :: dF, max_du, max_u_p, max_u_prev, scale_u_prev, scale_drhs
    REAL (pr)           :: error
    INTEGER             :: i, shift
    INTERFACE
      FUNCTION Fun (u_int, press_pr) RESULT(user_rhs)
        USE sizes
        USE share_kry
        USE precision
        IMPLICIT NONE
        REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_int
        REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: press_pr
        REAL (pr), DIMENSION (nwlt*ne) :: user_rhs
      END FUNCTION Fun
    END INTERFACE


    IF (par_rank.EQ.0) PRINT*,'...................Start of DRHS Debugging............................'
    ! int_Drhs_by_du = int_Drhs/RESHAPE(u_p+delta_thr,SHAPE=[nlocal*ne_local]) !analytical value

    DO i=1,ne_local
      shift = (i-1)*nlocal
      max_u_p   (i) = MAXVAL(ABS(u_p   (:,i)))
      max_u_prev(i) = MAXVAL(ABS(u_prev(:,i)))
      scale_drhs(i) = MAX(max_u_prev(i), delta_step) !, MAXVAL(ABS(diff_Drhs(shift+1:shift+nlocal))))
      CALL parallel_global_sum( REALMAXVAL=max_u_p   (i) )
      CALL parallel_global_sum( REALMAXVAL=max_u_prev(i) )
      CALL parallel_global_sum( REALMAXVAL=scale_drhs(i) )
      IF (max_u_p(i)>MAX(delta_step,max_u_prev(i)*delta_rel)) THEN
        scale_u_prev(i) = MAX(delta_step,max_u_prev(i)*delta_rel)/max_u_p(i)
      ELSE
        scale_u_prev(i) = 1.0_pr
      END IF
      s(:,i) = scale_u_prev(i)
    END DO

    int_Drhs_debug = (Fun (u_prev + s*u_p, press_prev) - Fun (u_prev, press_prev))/RESHAPE(s ,SHAPE=[nlocal*ne_local])
    diff_Drhs = int_Drhs_debug - int_Drhs
    ! Print*, 'diff_Drhs',diff_Drhs

    DO i=1,ne_local
      shift = (i-1)*nlocal
      dF(i) = MAXVAL(ABS(diff_Drhs(shift+1:shift+nlocal)))
      IF (par_rank.EQ.0) WRITE(*,'("dF=",E12.5," |dRHS|=",E12.5," |u|=",E12.5, " |up|=",E12.5)') dF(i), scale_drhs(i), max_u_prev(i), max_u_p(i)
    END DO



    ! DO i=1,ne_local
    !   shift = (i-1)*nlocal
    !   IF (par_rank.EQ.0) PRINT*,'u_p MAX MIN=',MAXVAL(ABS(u_p(:,i))),MINVAL(ABS(u_p(:,i)))
    !   max_u_p   (i) = MAXVAL(ABS(u_p   (:,i)))
    !   max_u_prev(i) = MAXVAL(ABS(u_prev(:,i)))
    !   CALL parallel_global_sum( REALMAXVAL=max_u_p   (i) )
    !   CALL parallel_global_sum( REALMAXVAL=max_u_prev(i) )
    !   IF (max_u_p(i)<delta_thr.AND.max_u_prev(i)<delta_thr) THEN
    !     du(:,i) = delta_step
    !   ELSEIF(max_u_p   (i)<delta_thr) THEN
    !     du(:,i) = max_u_prev(i)*delta_rel
    !   ELSEIF(max_u_prev(i)<delta_thr) THEN
    !     du(:,i) = max_u_p   (i)
    !   ELSEIF(max_u_p(i)<max_u_prev(i)) THEN
    !     du(:,i) = max_u_p   (i)
    !   ELSEIF(max_u_p(i)>=max_u_prev(i)) THEN
    !     du(:,i) = max_u_prev(i)*delta_rel
    !   ELSE
    !     print*, 'error', max_u_p(i), max_u_prev(i)
    !   END IF
    !   max_du(i) = MAXVAL(du(:,i))
    !   CALL parallel_global_sum( REALMAXVAL=max_du(i) )
    !   IF (par_rank.EQ.0) print*, 'max_du(',i,')=', max_du(i)
    !
    ! END DO
    ! int_Drhs_debug = increment_of_function(Fun, u_prev, du, press_prev, nlocal, ne_local)
    ! diff_Drhs = ABS(int_Drhs_debug - int_Drhs)
    ! dF = MAXVAL(diff_Drhs)
    ! CALL PRINT_MINMAX_ARRAY_1D_ANY(int_Drhs,'int_Drhs',nlocal*ne_local)
    ! CALL PRINT_MINMAX_ARRAY_1D_ANY(dF,'dF',nlocal*ne_local)
    ! DO WHILE(dF>tol_check_Drhs)
    !   du = du/5.0_pr
    !   int_Drhs_debug = increment_of_function(Fun, u_prev, du, press_prev, nlocal, ne_local)
    !   diff_Drhs = ABS(int_Drhs_debug - int_Drhs)
    !   dF = MAXVAL(diff_Drhs)
    !   CALL PRINT_MINMAX_ARRAY_1D_ANY(int_Drhs_debug,'int_Drhs_debug',nlocal*ne_local)
    !   CALL PRINT_MINMAX_ARRAY_1D_ANY(diff_Drhs,'diff_Drhs',nlocal*ne_local)
    ! END DO

    ! DO i=1,nlocal
    !   IF (diff_Drhs((dim+2)*nlocal+i)>0.1)Print*,'int_Drhs:',int_Drhs_by_du_debug((dim+2)*nlocal+i), int_Drhs_by_du((dim+2)*nlocal+i)
    ! END DO



    IF (par_rank.EQ.0) PRINT*, '........................Drhs end....................................'
    IF (par_rank.EQ.0) PRINT*, '....................................................................'
    IF (par_rank.EQ.0) PRINT*, '....................................................................'
    IF (par_rank.EQ.0) PRINT*, '....................................................................'
  END SUBROUTINE user_Drhs_debug

  SUBROUTINE user_Drhs_diag_debug(Fun, int_Drhs_diag_debug, int_Drhs_diag, u_p, u_prev, meth, nlocal, ne_local )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth, nlocal, ne_local
    INTEGER             :: i, j, shift
    REAL (pr)           :: dF
    INTEGER,   DIMENSION (Number_of_rand_points):: nlocal_arr_integ
    REAL (pr), DIMENSION (Number_of_rand_points):: nlocal_arr_real
    REAL (pr), DIMENSION (nlocal,ne_local)             :: du
    REAL (pr), DIMENSION (nlocal*ne_local)             :: user_Drhs
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(IN) :: int_Drhs_diag
    REAL (pr), DIMENSION (Number_of_rand_points*ne_local), INTENT(OUT):: int_Drhs_diag_debug

    INTERFACE
      FUNCTION Fun (u_p, u_prev, meth) RESULT(user_Drhs)
        USE sizes
        USE share_kry
        USE precision
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: meth
        REAL (pr), DIMENSION (nwlt,ne) :: u_p, u_prev
        REAL (pr), DIMENSION (nwlt*ne) :: user_Drhs
      END FUNCTION Fun
    END INTERFACE
    du = 0.0_pr
    nlocal_arr_integ = 1
    PRINT*, 'Drhs_diag_debug...'
    CALL RANDOM_SEED(size = Number_of_rand_points)
    CALL RANDOM_SEED(PUT = nlocal_arr_integ)
    CALL RANDOM_NUMBER(nlocal_arr_real) !between 0 and 1
    nlocal_arr_integ = FLOOR(nlocal*nlocal_arr_real)
    DO i=1,Number_of_rand_points
      DO j=1,ne
        shift = (j-1)*nlocal+nlocal_arr_integ(i)
        du (nlocal_arr_integ(i),j) = 1.0_pr
        user_Drhs = Fun (du, u_prev, meth)
        int_Drhs_diag_debug(i*j) = user_Drhs(shift)
        dF = ABS(int_Drhs_diag_debug(i*j) - int_Drhs_diag(shift))
        du (nlocal_arr_integ(i),j) = 0.0_pr
        IF (dF>10.0_pr**(-6))PRINT*, 'Drhs_diag point=', nlocal_arr_integ(i), 'num_eq=', j, 'dF_diag', dF
      END DO
    END DO

  END SUBROUTINE user_Drhs_diag_debug

  FUNCTION increment_of_function(Fun, u_prev, du, press_prev, nlocal, ne_local) RESULT(dFun)
    IMPLICIT NONE
    INTEGER,   INTENT(IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: du, u_prev
    REAL (pr), DIMENSION (nlocal),          INTENT(IN) :: press_prev
    REAL (pr), DIMENSION (nlocal)                      :: dFun
    INTERFACE
      FUNCTION Fun (u_int, press_pr) RESULT(user_rhs)
        USE sizes
        USE share_kry
        USE precision
        IMPLICIT NONE
        REAL (pr), DIMENSION (nwlt,ne), INTENT(IN) :: u_int
        REAL (pr), DIMENSION (nwlt),    INTENT(IN) :: press_pr
        REAL (pr), DIMENSION (nwlt*ne) :: user_rhs
      END FUNCTION Fun
    END INTERFACE

    dFun = (Fun (u_prev + du, press_prev) - Fun (u_prev, press_prev))/RESHAPE(du,SHAPE=[nlocal*ne_local])

  END FUNCTION

END MODULE check_Drhs_and_Drhs_diag
