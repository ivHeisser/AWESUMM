#include <math.h>

/* void hankel0_(double *x, double *ans) */
/* { */
/*   long double xx = *x; */

/*   ans[0] = j0(xx); */
/*   ans[1] = y0(xx); */

/* } */

/* void hankel1_(double *x, double *ans) */
/* { */
/*   long double xx = *x; */

/*   ans[0] = j1(xx); */
/*   ans[1] = y1(xx); */
/* } */

/* void hankel_(int *n, double *x, double *ans) */
/* { */
/*   long double xx = *x; */

/*   ans[0] = jn(*n,xx); */
/*   ans[1] = yn(*n,xx); */
/* } */


/* Hankel function of the 1st kind of order 0 */

void hankel0_(double *x, double *ans)
{
  ans[0] = j0(*x);
  ans[1] = y0(*x);

}

/* Hankel function of the 1st kind of order 1 */

void hankel1_(double *x, double *ans)
{
  ans[0] = j1(*x);
  ans[1] = y1(*x);
}

/* Hankel function of the 1st kind of order n */

void hankel_(int *n, double *x, double *ans)
{
  ans[0] = jn(*n,*x);
  ans[1] = yn(*n,*x);
}


/* Hankel function of the 2nd kind of order 0 */

void hankels0_(double *x, double *ans)
{
  ans[0] = j0(*x);
  ans[1] = -y0(*x);

}

/* Hankel function of the 2nd kind of order 1 */

void hankels1_(double *x, double *ans)
{
  ans[0] = j1(*x);
  ans[1] = -y1(*x);
}

/* Hankel function of the 2nd kind of order n */

void hankels_(int *n, double *x, double *ans)
{
  ans[0] = jn(*n,*x);
  ans[1] = -yn(*n,*x);
}


/* Bessel function order - */

void bessj0_(double *x, double *ans)
{
  *ans = j0(*x);

}

/* Bessel function order 1 */

void bessj1_(double *x, double *ans)
{
  *ans = j1(*x);
}

/* Bessel function order n */

void bessj_(int *n, double *x, double *ans)
{
  *ans = jn(*n,*x);
}

/* Bessel function order 0 */

void bessy0_(double *x, double *ans)
{
  *ans = y0(*x);
}

/* Bessel function order 1 */

void bessy1_(double *x, double *ans)
{
  *ans = y1(*x);
}

/* Bessel function of order n */

void bessy_(int *n, double *x, double *ans)
{
  *ans = yn(*n,*x);
}
