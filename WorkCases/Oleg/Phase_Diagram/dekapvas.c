/* --------------------- UNCLUDE PARTS --------------------- */
#include"callvas.c"
/* --------------------- UNCLUDE PARTS --------------------- */


int main()
{
/* Counters */
int m1,m2,phares[10];
double tk0cur,tk1cur,pb0cur,pb1cur,hrores[4];
/**/
/* Load Configuration */
if(!ynload) {loader(); ynload=1;}
/**/
/**/
/* Process All point */
for (tkcur=tkmin;tkcur<=tkmax;tkcur+=tkstp)
{
for (pbcur=pbmin;pbcur<=pbmax;pbcur+=pbstp)
	{
	/* GENERAL MIN G ASSEMBLAGE SERCH & PRINT */
	ptpoint(&tkcur,&pbcur, hrores, phares);
printf(" % 8.6f % 8.6f % 8.6e % 8.6e",hrores[0],hrores[1],hrores[2],hrores[3]); getchar();
for (m1=0;m1<cnum;m1++) printf(" %d",phares[m1]); getchar();
	}
/* 
*/
}
return 1;
}



