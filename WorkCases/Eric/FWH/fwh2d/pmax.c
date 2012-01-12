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
  int nsamples = 0;
  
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
    if( argc > 4 ) 
      nsamples = atoi(argv[4]);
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
    
    prms = sqrt(prms / ct);
    printf("%12.3e %12.3e %12.3e %12.3e %12.3e %12.3e\n", 
	   prms*c, prms*s, pmax*c, pmax*s, prms, pmax);
  } else {

    /* Sum up the energy over the indicated bands
       OUTPUT IS ASSUMED TO BE Gpp WITH ENERGY DEPENDENT ON THE
       BIN WIDTH, i.e. not spectral density (1 Hz bin widths) */

//    To obtain total P^2 energy,  sum up the P^2 values within each band

    ct = 0;
    while (fscanf(fpi, "%*lf %lf %*lf", &p) != EOF) {
      fgets(junk, 80, fpi);  /* skip the rest of the line */
      ct += 1;
      if( ct >= w_line1 && ct <= w_line2) 
        pmax += p;
    }

    /* Don't Multiply by two since we used a complex fft of real data which
       puts half the energy in the -I and +I parts */
    printf("%12.3e %12.3e\n", pmax*c, pmax*s);
  }
    
  fclose(fpi);
}
  
