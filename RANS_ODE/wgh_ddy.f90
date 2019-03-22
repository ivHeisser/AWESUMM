function wgh_ddy(k, n_l, n_h, h)
  USE precision
  implicit none
  integer :: k, n_l, n_h, l
  real(pr) :: wgh_ddy, h, prd1, prd2

  !n_l - How many point do I want to use to the left  
  !n_h - How many point do I want to use to the right 

  !EXAMPLE
  !n_l = -1, n_h = 1 - Calculates the weight in point  0 using symetric
  !stencil with 1 point on the left and 1 point on the right
  !n_l = 0, n_h = 2  - Calculates the weight in point  0 using assymetric
  !stencil with 0 point on the left and 2 point on the right

  wgh_ddy=0;

  IF (k == 0) THEN
     wgh_ddy = 0.0_pr
     DO l = n_l, -1
        wgh_ddy = wgh_ddy + 1.0_pr / ( -l*h )
     END DO
     DO l = 1, n_h
        wgh_ddy = wgh_ddy + 1.0_pr / ( -l*h )
     END DO
  ELSE
     prd1 = 1.0_pr
     prd2 = 1.0_pr
     !********* Numerator **************
     DO l =  n_l, k-1
        prd2 = prd2*( (k-l)*h )
     END DO
     DO l = k+1, n_h
        prd2 = prd2*( (k-l)*h )
     END DO
     !********* Denominator **************
     DO l = n_l, MIN (0, k) - 1
        prd1 = prd1*( -l*h )
     END DO
     DO l = MIN (0, k) + 1, MAX (0, k) - 1
        prd1 = prd1*( -l*h )
     END DO
     DO l = MAX (0, k) + 1, n_h
        prd1 = prd1*( -l*h )
     END DO
     wgh_ddy = prd1/prd2
  END IF

end function wgh_ddy
