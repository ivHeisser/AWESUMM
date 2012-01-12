#include <stdio.h>
#include <stdlib.h>
#include <strings.h>
#include <math.h>
#include <ctype.h>

#define MIN(a,b) (((a)<(b))?(a):(b))
#define MAX(a,b) (((a)>(b))?(a):(b))
#define BAND_MAX 250

typedef struct
{
  float f;
  float amp;
} spectra;

typedef struct
{
  float l; /* Lower band limit */
  float c; /* Center frequency */
  float u; /* Upper band limit */
} band_info;

#define Pref (20.0e-6)
#define RHOo 1.2250
#define Co 343.0
#define Lo 6.1788548


main()
{
  FILE *fp_in, *fp_out;
  char fname_in[80], fname_out[80];
  char line[350];
  int i, band, npts;
  int band_start, band_end;
  band_info bands[BAND_MAX];
  spectra spec[33000];
  spectra twelfth[BAND_MAX];
  float df, df_2, sum, fac12;

  /* Twelfth octave factor => Fl = Fc / fac12, Fu = Fc * fac12  */

  fac12 = pow(2.0, 1.0/24.0);

  /* First define the twelfth octave bands */

  for( i = 0; i < BAND_MAX; i++) {
    bands[i].c = pow(10, i / 40.0);
    bands[i].l = bands[i].c / fac12;
    bands[i].u = bands[i].c * fac12;

    twelfth[i].f = bands[i].c;
  }

  /* Determine the i/o file names */

  printf("Enter the input file name ? ");
  scanf("%s", fname_in);

  printf("\n\nEnter the output file name ? ");
  scanf("%s", fname_out);

  sprintf(fname_out, "%s.12", fname_out);


  /* Read in the spectra */

  i = 0;
  if ((fp_in = fopen(fname_in, "r")) == NULL)
    return(0); 

  while ( fgets(line, 350, fp_in) != NULL ) {

    if( isdigit(line[0]) || (line[0] == '.' && isdigit(line[1]))
	|| line[0] == ' ') {
      sscanf(line, "%f %f", &spec[i].f, &spec[i].amp);
      if( spec[i].f > 0 ) i += 1;
    }

  }

  fclose(fp_in);
  npts = i;

  /* We already have 2 |P|^2 / Nsamples = Gxx, but need to dimensionalize */

  for( i = 0; i < npts; i++ ) {
    spec[i].amp *= RHOo*RHOo * pow(Co,4);
    spec[i].f *= Co/Lo / (2.0 * M_PI);
  }

  df = spec[1].f - spec[0].f;
  df_2 = df / 2.0;

  /* Integrate the spectra over each of the relevant bands */

  band_start = 0;
  band_end = BAND_MAX - 1;
  
  while( bands[band_start].u < (spec[0].f - df_2) && band_start < BAND_MAX-1 )
    band_start++;

  while( bands[band_end].l > (spec[npts-1].f + df_2) && band_end > 0 )
    band_end--;

  i = 0;
  for( band = band_start; band <= band_end; band++ ) {

    sum = 1.e-25;

    if( (spec[i].f - df_2) < bands[band].l ) {
      sum += spec[i].amp * (MIN(bands[band].u, spec[i].f+df_2)
			    - bands[band].l) / df;
      if ( (spec[i].f + df_2) <= bands[band].u ) 
	i += 1;
    }

    while( i < npts && (spec[i].f + df_2) <= bands[band].u )
      sum += spec[i++].amp;

    if( i < npts && (spec[i].f + df_2) > bands[band].u ) {
      sum += spec[i].amp * (bands[band].u - 
			    MAX(bands[band].l, (spec[i].f-df_2))) / df;
    }

    /* Convert to dB */

    twelfth[band].amp = MAX(10.0 * log10(sum/(Pref*Pref)), 0.0);

  }


  if ((fp_out = fopen(fname_out, "w")) == NULL)
    return(0); 


  for( band = band_start; band <= band_end; band++) {

    fprintf(fp_out, "%f %f\n", twelfth[band].f, twelfth[band].amp);

  }

  fclose( fp_out );

}
  
