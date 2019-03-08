function wgh_d2dy(k, n_l, n_h, h)
  USE precision
  implicit none
  integer :: k, n_l, n_h, l, ll, lr
  real(pr) :: wgh_d2dy, h, prd1, prd2, prd3

  wgh_d2dy=0;

  prd1 = 0.0_pr
  prd2 = 1.0_pr
  !********* Numerator **************
  DO l =  n_l, k-1
     prd2 = prd2*( (k-l)*h )
  END DO
  DO l = k+1, n_h
     prd2 = prd2*( (k-l)*h )
  END DO
  !*********Denominator **************
  DO l = n_l, n_h
     IF (l /= k) THEN
        DO lr = n_l, n_h
           IF (lr /= k .AND. lr /= l) THEN
              prd3 = 1.0_pr
              DO ll = n_l, n_h
                 IF (ll /= k .AND. ll /= lr .AND. ll /= l) THEN
                    prd3 = prd3*( -ll*h )
                 END IF
              END DO
              prd1 = prd1 + prd3
           END IF
        END DO
     END IF
  END DO
  wgh_d2dy = prd1/prd2

end function wgh_d2dy
