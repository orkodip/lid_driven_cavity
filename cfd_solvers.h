/*UNIVERSAL HEADER FILE FOR DIFFERENT CFD APPLICATIONS

CREATED BY - ORKODIP MOOKHERJEE (09/04/2020)

CONTENTS

1) SIGN FUNCTION
2) THOMAS' TDMA ALGORITHM WITH BACKWARD SUBSTITUTION
3) MAXIMUM OF TWO NUMBERS
4) MINIMUM OF TWO NUMBERS
5) CHECK WHETHER A NUMBER IS GREATER THAN ZERO OR NOT
6) MAXIMUM OF THREE NUMBERS
7) MINIMUM OF THREE NUMBERS

*/

#define SGN(A) ((A)>=0.0 ? 1.0 : -1.0)

void tdma_bs(int n, double *a, double *b, double *c, double *d)
{
	//TDMA ALGORITHM STARTS
	for (int i=0;i<n;i++)
	{
		if (i==0)
		{
			c[0]/=b[0];
			d[0]/=b[0];
		}
		else
		{
			c[i]/=(b[i]-a[i]*c[i-1]);
			d[i]=(d[i]-a[i]*d[i-1])/(b[i]-a[i]*c[i-1]);
		}
	}
	//TDMA ALGORITHM ENDS

	//BACKWARD SUBSTITUTION BEGINS

	a[n-1]=d[n-1];
	for (int i=(n-2);i>=0;i--)
		a[i]=(d[i]-c[i]*a[i+1]);

	//BACKWARD SUBSTITUTION ENDS
}

double MAX2 (double a, double b)
{
	if (a>=b)
		return a;
	else
		return b;
}

double MIN2 (double a, double b)
{
	if (a<=b)
		return a;
	else
		return b;
}

double CHK(double a)
{
	if (a>=0.0)
		return 1.0;
	else
		return 0.0;
}

double MAX3(double a,double b,double c)
{
	if((a>=b)&&(a>=c)) return a;
	else if((b>=a)&&(b>=c)) return b;
	else return c;
}

double MIN3(double a,double b,double c)
{
	if((a<=b)&&(a<=c)) return a;
	else if((b<=a)&&(b<=c)) return b;
	else return c;
}
