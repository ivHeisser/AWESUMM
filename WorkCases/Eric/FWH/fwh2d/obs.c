#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define ABS(x) ((x)>=0?(x):-(x))
#define MAX(a,b)     (((a)>(b))?(a):(b))

/* this program writes out the contents of file observers.in to stdout
It requires two arguments. The usage is >obs npts radius where
npts is an integer and radius is the radius of a circle.
*/


main(int argc, char *argv[])
{
  int ct, npts;
  double theta, r, x, y, dtheta;
  
  if( argc != 3 ) {
    printf("usage: obs npts radius\n");
    exit(1);
  }
 
  r = atof(argv[2]);
  npts = atoi(argv[1]);

  printf("%-5d \n", npts);

  dtheta = 2.0 * M_PI / npts;
  for( ct = 0; ct < npts; ct++ ) {
    theta = ct * dtheta;
    x = r * cos(theta);
    y = r * sin(theta);
    printf("%17.9e %17.9e \n", x, y);
  }

  printf("dtheta = %f deg. with a radius of %f \n", dtheta*180.0/M_PI, r);
  

}

