#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define ABS(x) ((x)>=0?(x):-(x))
#define MAX(a,b)     (((a)>(b))?(a):(b))

/* this program reads in a file with time vs pressure and prints out
   the rms and maximum pressures 
*/


main(int argc, char *argv[])
{
  FILE *fpi, *fpi2;
  int ct, line, length, w_line1, w_line2;
  double x, y, p, pmax, prms, r, theta, c, s;
  double f1, f2, df;
  char junk[181], *mark;

  if( argc < 2 ) {
    printf("usage: pmax filename (line#)\n");
  }

  if ((fpi = fopen(argv[1], "r")) == NULL)
    return(0);

  if ((fpi2 = fopen("observers.in", "r")) == NULL)
    return(0);

  mark = strchr(argv[1],'.');
  length = mark - &(argv[1][2]); 
  strncpy(junk, &(argv[1][2]), length);
  junk[length] = '\0';
  line = atoi(junk);

  if( argc > 2 ) {
    w_line1 = atoi(argv[2]);
    w_line2 = atoi(argv[3]);
  } else
    w_line1 = 0;

  for( ct = 0; ct < line; ct++ )
    fgets(junk, 80, fpi2);  /* skip line */

  fscanf(fpi2, "%lf %lf", &x, &y);
  fclose(fpi2);
  r = hypot(x, y);
  theta = atan2(y, x);
    
    
  c = cos(theta);
  s = sin(theta);
  pmax = 0.0;
  prms = 0.0;
  if( w_line1 == 0 ) {
    ct = 0;
    while (fscanf(fpi, "%lf %lf", &x, &p) != EOF) {
      fgets(junk, 80, fpi);  /* skip the rest of the line */
      pmax = MAX(pmax, fabs(p));
      prms += p * p;
      ct += 1;
    }
    
    prms = prms / ct;

    /* dimensionalize p */

    prms = prms * 1.19 * 340 * 340 * 1.19 * 340 * 340;
    pmax = pmax * 1.19 * 340 * 340 * 1.19 * 340 * 340;

    printf("%12.3e %12.3e %12.3e %12.3e %12.3e %12.3e\n", 
	   prms*c, prms*s, pmax*c, pmax*s, prms, pmax);
  } else {

    /* figure out the df */

    fscanf(fpi, "%lf %*lf", &f1);
    fgets(junk, 180, fpi);  /* skip the rest of the line */
    fscanf(fpi, "%lf %*lf", &f2);

    df = f2 - f1;

    /* G back to the top of the file */

    rewind(fpi);

    /* skip over unwanted bands */
    for( ct = 1; ct < w_line1; ct++ ) {
      fgets(junk, 180, fpi);  /* skip the rest of the line */
    }

    /* Sum up the energy over the indicated bands */
    for( ct = w_line1; ct <= w_line2; ct++ ) {
      fscanf(fpi, "%*lf %lf", &p);
      fgets(junk, 180, fpi);  /* skip the rest of the line */

      /* p is the sqrt of the autospectra referenced to 1 Hz bandwidths */

      prms += p*p * df;
    }

    prms = prms;

    printf("%12.3e %12.3e\n", prms*c, prms*s);
  }
    
  fclose(fpi);
}
  
