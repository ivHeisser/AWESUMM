#include <stdio.h>

int write_real_3( u,n, filename , len_filename )
  int n, len_filename;
  double u[]; 
  char  filename[];
{
  FILE *fp, *fopen();

  filename[len_filename] = '\0'; //add null

  if( (fp = fopen(filename, "w") ) != NULL ) {
      if( fwrite(u,4,n,fp) != 4*n ) {
	     printf("write_real_3(), Error in writing");
		 return(0);
	  }
  }else{
		 printf("write_real_3(), Error in opening file: %s", filename );
		 return(0);
  }
  return(1);
}