MODULE check_Drhs_and_Drhs_diag

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE wlt_trns_mod
  USE wlt_trns_vars
  USE wlt_trns_util_mod
  USE io_3d_vars
  USE util_mod
  USE util_vars
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE vector_util_mod
  USE input_file_reader
  USE parallel
  USE error_handling

  LOGICAL,   PROTECTED :: debug_Drhs = .FALSE., debug_Drhs_diag = .FALSE.
  INTEGER,   PROTECTED :: Number_of_rand_points = 100
  REAL (pr), PROTECTED :: delta_thr = 1.0E-12_pr, delta_rel = 1.0E-5_pr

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
    CALL input_real ('delta_tr',delta_thr,'default', 'delta_thr: threshold of ')
    CALL input_real ('delta_rel',delta_rel,'default', 'delta_rel: threshold of')

  END SUBROUTINE debug_Drhs_read_input

  SUBROUTINE user_Drhs_debug(Fun, press_prev, int_Drhs_debug, int_Drhs, u_p, u_prev1, meth, nlocal, ne_local )
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth, nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(IN) :: u_p, u_prev1
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(IN) :: int_Drhs
    REAL (pr), DIMENSION (nlocal),    INTENT(IN) :: press_prev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(OUT):: int_Drhs_debug
    REAL (pr), DIMENSION (nlocal,ne_local)             :: u_prev2, du
    REAL (pr), DIMENSION (       ne_local)             :: scalenorm, minnorm, maxnorm
    REAL (pr)           :: dF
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
    !  scale_i = max(delta_rel*norm(u_prev),norm(u_p),delta_thr)
    !  du = delta_rel*u_p/scale_i   !???
    ! a_i = MAX(norm(u_p_i),norm(u_prev_i))
    ! a_i=
    DO i=1,ne_local
      maxnorm(i) = MAX(MAXVAL(u_p(:,i)),delta_thr)
      minnorm(i) = MIN( delta_rel*MAXVAL(u_prev1(:,i)), MAXVAL(u_p(:,i))  )
      minnorm(i) = MAX(minnorm(i),delta_thr)
      CALL parallel_global_sum( REALMAXVAL=maxnorm(i) )
      CALL parallel_global_sum( REALMINVAL=minnorm(i) )
      scalenorm(i) = minnorm(i)/maxnorm(i)
      IF (par_rank.EQ.0) print*, 'scale()',i,')=',scalenorm(i)
      du(:,i) = scalenorm(i)*ABS(u_p(:,i)-delta_thr/delta_rel)
    END DO
    ! min and max separately and parallel
    ! scale = Min(delta_rel*norm(u_prev),norm(u_p))/max(norm(u_p),delta_thr)
    ! du =u_p*scale

    ! IF (MINVAL(ABS(du))<delta_thr) THEN
    !   PRINT*, "du<delta_thr", du, '<',delta_thr
    !   STOP
    ! END IF
    u_prev2 = u_prev1 + du
    int_Drhs_debug = (Fun (u_prev2, press_prev) - Fun (u_prev1, press_prev))/RESHAPE(du,SHAPE=[nlocal*ne_local])
    dF = MAXVAL(ABS(int_Drhs_debug - int_Drhs))
    IF (dF>10.0_pr**(-5)) PRINT*, 'Drhs point=', MAXLOC(ABS(int_Drhs_debug - int_Drhs)), ', dDrhs=', dF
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



END MODULE check_Drhs_and_Drhs_diag
