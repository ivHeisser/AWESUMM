/* This code reads in the output section from a cfl3d input file and
 * writes out a fwh.orient file assuming that all of the listed surfaces
 * are solid surfaces, i.e. you want the normal to point away from the solid
 * surface.
*/

#include<stdio.h>

#define LINE_LENGTH 1000

main()
{

  int n, i;
  int ngrid;
  int grid, iptyp, iinc, jinc, kinc, ijkmin[3], ijkmax[3];
  FILE *fpi, *fpo;
  char fin[80], line[LINE_LENGTH];
      
  printf("Enter the name of the cfl3d input file ? \n");
  scanf("%s", fin);

  if( (fpi = fopen(fin, "r")) == NULL ) {
    printf("Input file %s not found\n\n", fin);
    return(0);
  }


  if( (fpo = fopen("fwh.orient", "w")) == NULL ) {
    printf("Unable to open output file\n\n");
    return(0);
  }
    

  fgets(line, LINE_LENGTH, fpi);
  fscanf(fpi, "%d", &ngrid);
  fgets(line, LINE_LENGTH, fpi);
  fgets(line, LINE_LENGTH, fpi);

  fprintf(fpo, "%d\n", ngrid);

  for( n = 0; n < ngrid; n++ ) {
    fscanf(fpi, "%d %d %d %d %d %d %d %d %d %d %d",
	   &grid, &iptyp, &(ijkmin[0]), &(ijkmax[0]), &iinc, 
	   &(ijkmin[1]), &(ijkmax[1]), &jinc, 
	   &(ijkmin[2]), &(ijkmax[2]), &kinc);

    for( i = 0; i < 3; i++ )
      if( ijkmin[i] == ijkmax[i] ) {
	if( ijkmin[i] == 1 )
	  fprintf(fpo, "%5d  %3d\n", n+1, -(i+1));
	else
	  fprintf(fpo, "%5d  %3d\n", n+1, i+1);
	break;
      }
  }

  fclose(fpi);
  fclose(fpo);

}
