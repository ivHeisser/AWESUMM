#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define ABS(x) ((x)>=0?(x):-(x))
#define MAX(a,b)     (((a)>(b))?(a):(b))

/* this program writes out to stdout what is needed for the file observers.in
   The observers are located on the surface of a hemisphere of radius argv[2].
   The number of points in theta and phi are npts = argv[1]. Only the
   lower half of the sphere is used.
*/


main(int argc, char *argv[])
{
  int i, j, npts;
  double theta, r, x, y, z, dtheta, phi, dphi;
  
  if( argc != 3 ) {
    printf("usage: obs3 npts radius\n");
    exit(1);
  }

  r = atof(argv[2]);
  npts = atoi(argv[1]);

  printf("%-5d \n", npts * (npts/2-1) + 1);

  dphi = 0.5 * M_PI / (npts/2 - 1.0);
  dtheta = 2.0 * M_PI / npts;
  for( i = 0; i < npts/2 - 1; i++ ) {
    phi = 0.5 * M_PI + i * dphi;
    for( j = 0; j < npts; j++ ) {
      theta = j * dtheta;
      x = r * sin(phi) * cos(theta);
      y = r * sin(phi) * sin(theta);
      z = r * cos(phi);
      printf("%16.8e %16.8e %16.8e %12.5e %12.5e\n", x, y, z, 0.0, 0.0);
    }
  }

  /* Only do the singular point once */

  i = npts/2-1;

  phi = 0.5 * M_PI + i * dphi;
  j = 0;
  theta = j * dtheta;
  x = r * sin(phi) * cos(theta);
  y = r * sin(phi) * sin(theta);
  z = r * cos(phi);
  printf("%16.8e %16.8e %16.8e %12.5e %12.5e\n", x, y, z, 0.0, 0.0);


  printf("dtheta = %f deg. with a radius of %f \n", dtheta*180.0/M_PI, r);
  

}


