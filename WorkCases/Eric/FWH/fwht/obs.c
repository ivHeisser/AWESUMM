#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define ABS(x) ((x)>=0?(x):-(x))
#define MAX(a,b)     (((a)>(b))?(a):(b))

/* this program writes out the file observers.in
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
    printf("%16.8e %16.8e %16.8e %12.5e %12.5e\n", x, y, 0.0, 0.0, 0.0);
  }

  printf("dtheta = %f deg. with a radius of %f \n", dtheta*180.0/M_PI, r);
  

}


