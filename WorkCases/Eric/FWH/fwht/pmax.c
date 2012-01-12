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
  char junk[181], *mark;

  if( argc < 2 ) {
    printf("usage: pmax filename (line#)\n");
    exit(0);
  }

  if ((fpi = fopen(argv[1], "r")) == NULL) {
    printf("Could not open the file %s\n", argv[1]);
    return(0);
  }

  if ((fpi2 = fopen("observers.in", "r")) == NULL) {
    printf("Could not open the file observers.in\n");
    return(0);
  }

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
    
    prms = sqrt(prms / ct) * M_SQRT2;
    printf("%12.3e %12.3e %12.3e %12.3e %12.3e %12.3e\n", 
	   prms*c, prms*s, pmax*c, pmax*s, prms, pmax);
  } else {

    /* skip over unwanted bands */
    for( ct = 1; ct < w_line1; ct++ ) {
      fgets(junk, 180, fpi);  /* skip the rest of the line */
    }

    /* Sum up the energy over the indicated bands */
    for( ct = w_line1; ct <= w_line2; ct++ ) {
      fscanf(fpi, "%*lf %*lf %*lf %lf", &p);
      fgets(junk, 180, fpi);  /* skip the rest of the line */
      pmax += p;
    }

    /* Multiply by two since we used a complex fft of real data which
       puts half the energy in the -I and +I parts */
    printf("%12.3e %12.3e\n", 2.*pmax*c, 2.*pmax*s);
  }
    
  fclose(fpi);
}
  
